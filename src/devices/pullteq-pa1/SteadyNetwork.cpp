#include "devices/pullteq-pa1/SteadyNetwork.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace analog::pullteq_pa1 {

namespace {

using analog::math::addProduct;
using analog::math::DoublePair;
using analog::math::splat;

constexpr std::size_t decayCount = 4;
// Largest error of the finished coordinates that is accepted, relative to 1. Usual: 1e-14. More comes
// from a pole that hardly takes part and sits all but on the resonance.
constexpr double acceptedError = 1.0e-10;

template <std::size_t N> using Matrix = std::array<std::array<double, N>, N>;

// Eigenvalues (left on the diagonal) and eigenvectors (columns) of a symmetric matrix, by Jacobi
// rotations. Each sweep squares what is left beside the diagonal; five are enough here.
void diagonalize(Matrix<decayCount> &a, Matrix<decayCount> &vectors) noexcept {
    vectors = {};
    for (std::size_t i = 0; i < decayCount; ++i)
        vectors[i][i] = 1.0;
    for (int sweep = 0; sweep < 12; ++sweep) {
        double beside = 0.0;
        double diagonal = 0.0;
        for (std::size_t p = 0; p < decayCount; ++p) {
            diagonal += a[p][p] * a[p][p];
            for (std::size_t q = p + 1; q < decayCount; ++q)
                beside += a[p][q] * a[p][q];
        }
        if (beside <= 1.0e-36 * diagonal)
            return;
        for (std::size_t p = 0; p < decayCount; ++p) {
            for (std::size_t q = p + 1; q < decayCount; ++q) {
                if (a[p][q] == 0.0)
                    continue;
                const double theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                const double t =
                    std::copysign(1.0, theta) / (std::abs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0);
                const double s = t * c;
                for (std::size_t k = 0; k < decayCount; ++k)
                    a[k][p] = c * a[k][p] - s * std::exchange(a[k][q], s * a[k][p] + c * a[k][q]);
                for (std::size_t k = 0; k < decayCount; ++k)
                    a[p][k] = c * a[p][k] - s * std::exchange(a[q][k], s * a[p][k] + c * a[q][k]);
                for (std::size_t k = 0; k < decayCount; ++k)
                    vectors[k][p] = c * vectors[k][p] -
                                    s * std::exchange(vectors[k][q],
                                                      s * vectors[k][p] + c * vectors[k][q]);
            }
        }
    }
}

double dot(const PerPart<double> &a, const PerPart<double> &b) noexcept {
    double sum = 0.0;
    for (std::size_t i = 0; i < networkPartCount; ++i)
        sum += a[i] * b[i];
    return sum;
}

// The left vector of a pole from its right one, thanks to the symmetry (NetworkMatrix).
PerPart<double> turnCoil(PerPart<double> v) noexcept {
    v[boostCoil] = -v[boostCoil];
    return v;
}

// The poles of the network. Without the boost branch the four other capacitors form a symmetric
// system, which rotates into four separate decays. The boost branch couples them through its
// current. A pole z of the whole is where
//   f(z) = (z^2 - 1) / (c (z + 1) + l (1 - z)) + y - sum p_j^2 / (z - decay_j) = 0,
// c and l twice the steps of the branch's capacitor and coil, y its admittance and p_j its coupling
// to decay j.
class Poles {
  public:
    explicit Poles(const NetworkMatrix &network) noexcept
        : cap_(network.root[boostCap]), coil_(network.root[boostCoil]),
          admittance_(network.loss[boostCap][boostCap] / (cap_ * cap_)) {
        Matrix<decayCount> y{};
        for (std::size_t i = 0; i < decayCount; ++i)
            for (std::size_t j = 0; j < decayCount; ++j)
                y[i][j] = network.loss[i + 1][j + 1];
        diagonalize(y, turn_);
        for (std::size_t j = 0; j < decayCount; ++j) {
            decay_[j] = 1.0 - y[j][j];
            for (std::size_t i = 0; i < decayCount; ++i)
                coupling_[j] += turn_[i][j] * network.loss[i + 1][boostCap] / cap_;
            order_[j] = j;
        }
        std::sort(order_.begin(), order_.end(),
                  [&](std::size_t i, std::size_t j) { return decay_[i] < decay_[j]; });
    }

    // A pole as a distance from a decay near it, so that it stays exact even when a branch hardly
    // couples and the pole all but sits on the decay.
    struct Place {
        std::size_t decay; // decayCount: the distance is from 1
        double distance;
    };
    [[nodiscard]] double at(const Place &place) const noexcept {
        return from(place) + place.distance;
    }

    // f runs from minus to plus infinity between two neighbouring decays, and from minus infinity to
    // f(1) > 0 above the last one. So there is a real pole in each gap. gap: 0 to 3.
    [[nodiscard]] Place inGap(std::size_t gap) const noexcept {
        const std::size_t above = gap + 1 < decayCount ? order_[gap + 1] : decayCount;
        const double middle = 0.5 * (from({above, 0.0}) - decay_[order_[gap]]);
        const bool nearLower = valueAt({order_[gap], middle}).value > 0.0;
        Place place{nearLower ? order_[gap] : above, 0.0};
        double low = nearLower ? 0.0 : -middle;
        double high = nearLower ? middle : 0.0;
        place.distance = 0.5 * (low + high);
        for (int step = 0; step < 80; ++step) {
            const Value v = valueAt(place);
            const bool falling = place.decay < decayCount && place.distance < 0.0;
            const bool tooHigh = falling ? v.value < 0.0 : v.value > 0.0;
            (tooHigh ? high : low) = place.distance;
            double next = place.distance - v.value / v.slope;
            if (!(next > low && next < high))
                next = 0.5 * (low + high);
            const double move = std::abs(next - place.distance);
            place.distance = next;
            if (move <= 2.0 * std::numeric_limits<double>::epsilon() * std::abs(next))
                break;
        }
        return place;
    }

    // The pole at z, known but for the last digits, with the exact distance from the nearest decay.
    [[nodiscard]] Place near(double z) const noexcept {
        Place place{0, 0.0};
        for (std::size_t j = 1; j < decayCount; ++j)
            if (std::abs(z - decay_[j]) < std::abs(z - decay_[place.decay]))
                place.decay = j;
        place.distance = z - decay_[place.decay];
        for (int step = 0; step < 3; ++step) {
            const Value v = valueAt(place);
            place.distance -= v.value / v.slope;
        }
        return place;
    }

    // The pole's right vector, of length 1.
    [[nodiscard]] PerPart<double> vector(const Place &place) const noexcept {
        const double z = at(place);
        const double divider = this->divider(z);
        std::array<double, decayCount> parts{};
        double boostPart = 1.0;
        if (place.decay < decayCount &&
            std::abs(place.distance) <= std::numeric_limits<double>::min()) {
            parts[place.decay] = 1.0; // it does not couple at all
            boostPart = 0.0;
        } else {
            for (std::size_t j = 0; j < decayCount; ++j)
                parts[j] = -coupling_[j] / distanceTo(j, place);
        }
        PerPart<double> v{};
        v[boostCap] = boostPart * cap_ * (z + 1.0) * divider;
        v[boostCoil] = boostPart * coil_ * (z - 1.0) * divider;
        for (std::size_t i = 0; i < decayCount; ++i)
            for (std::size_t j = 0; j < decayCount; ++j)
                v[i + 1] += turn_[i][j] * parts[j];
        const double length = 1.0 / std::sqrt(dot(v, v));
        for (double &value : v)
            value *= length;
        return v;
    }

  private:
    [[nodiscard]] double from(const Place &place) const noexcept {
        return place.decay < decayCount ? decay_[place.decay] : 1.0;
    }
    [[nodiscard]] double distanceTo(std::size_t decay, const Place &place) const noexcept {
        return decay == place.decay ? place.distance
                                    : (from(place) - decay_[decay]) + place.distance;
    }
    [[nodiscard]] double divider(double z) const noexcept {
        return 1.0 / (cap_ * cap_ * (z + 1.0) + coil_ * coil_ * (1.0 - z));
    }
    // f and its slope; near a decay f times the distance, which has no infinity there.
    struct Value {
        double value, slope;
    };
    [[nodiscard]] Value valueAt(const Place &place) const noexcept {
        const double z = at(place);
        const double divider = this->divider(z);
        const double up = cap_ * (z + 1.0) * divider;
        const double down = coil_ * (z - 1.0) * divider;
        Value f{(z * z - 1.0) * divider + admittance_, up * up - down * down};
        for (std::size_t j = 0; j < decayCount; ++j) {
            if (j == place.decay)
                continue;
            const double part = coupling_[j] / distanceTo(j, place);
            f.value -= part * coupling_[j];
            f.slope += part * part;
        }
        if (place.decay == decayCount)
            return f;
        const double own = coupling_[place.decay];
        return {f.value * place.distance - own * own, f.value + f.slope * place.distance};
    }

    double cap_, coil_;
    double admittance_;
    Matrix<decayCount> turn_{};
    std::array<double, decayCount> decay_{};
    std::array<double, decayCount> coupling_{};
    std::array<std::size_t, decayCount> order_{}; // of the decays, upwards
};

// A real pole that gets a state of its own.
struct Single {
    double pole = 0.0;
    PerPart<double> right{};
    double size = 0.0;  // left vector times right vector
    double drive = 0.0; // of its state by the input
};

Single single(const Poles &poles, const Poles::Place &place, const PerPart<double> &driven) noexcept {
    Single s;
    s.pole = poles.at(place);
    s.right = poles.vector(place);
    const PerPart<double> left = turnCoil(s.right);
    s.size = dot(left, s.right);
    s.drive = dot(left, driven) / s.size;
    return s;
}

// Four real poles for the decays; the resonance is what is left. Each of the four gaps has a real
// pole. If the other two are real as well, it matters which two make the pair: one that hardly
// couples to the boost branch would leave it without good coordinates. As the coil is the one part
// with a turned sign, one of six real poles has a negative size, and only with that one can another
// pole meet and turn complex. The two smallest sizes are this pole and the one closest to doing so.
std::array<Single, decayCount> chooseSingles(const NetworkMatrix &network) noexcept {
    const Poles poles(network);
    std::array<Single, decayCount + 2> all{};
    // Sum of the poles and of their squares, from the matrix, less those that are found.
    double sum = 0.0, squares = 0.0;
    const auto entry = [&](std::size_t i, std::size_t j) {
        return (i != j ? 0.0 : i == boostCoil ? -1.0 : 1.0) - network.loss[i][j];
    };
    for (std::size_t i = 0; i < networkPartCount; ++i) {
        sum += entry(i, i);
        for (std::size_t j = 0; j < networkPartCount; ++j)
            squares += entry(i, j) * entry(j, i);
    }
    for (std::size_t gap = 0; gap < decayCount; ++gap) {
        all[gap] = single(poles, poles.inGap(gap), network.drive);
        sum -= all[gap].pole;
        squares -= all[gap].pole * all[gap].pole;
    }
    const double apart = 2.0 * squares - sum * sum; // squared
    if (apart > 0.0) {
        const double half = 0.5 * std::sqrt(apart);
        all[4] = single(poles, poles.near(0.5 * sum - half), network.drive);
        all[5] = single(poles, poles.near(0.5 * sum + half), network.drive);
        const auto smaller = [](const Single &a, const Single &b) { return a.size < b.size; };
        for (const auto last : {all.end() - 1, all.end() - 2})
            std::iter_swap(last, std::min_element(all.begin(), last + 1, smaller));
    }
    return {all[0], all[1], all[2], all[3]};
}

} // namespace

// The four poles of chooseSingles() get a state each. The other two are the resonance. They need not
// be known: the plane of the state space that the four leave over is enough.
bool SteadyNetwork::prepare(const NetworkMatrix &network, double outputOffset) noexcept {
    const std::array<Single, decayCount> singles = chooseSingles(network);
    const auto advance = [&](const PerPart<double> &state, double input) {
        PerPart<double> next{};
        for (std::size_t i = 0; i < networkPartCount; ++i)
            next[i] = (i == boostCoil ? -state[i] : state[i]) - dot(network.loss[i], state) +
                      network.drive[i] * input;
        return next;
    };
    const auto output = [&](const PerPart<double> &state) { return dot(network.share, state); };

    // The resonance's plane: the boost branch's own two directions without their share of the four.
    std::array<PerPart<double>, 2> plane{};
    plane[0][boostCap] = 1.0;
    plane[1][boostCoil] = 1.0;
    for (PerPart<double> &u : plane) {
        const PerPart<double> before = u;
        for (std::size_t i = 0; i < decayCount; ++i) {
            const double share = dot(turnCoil(singles[i].right), before) / singles[i].size;
            for (std::size_t k = 0; k < networkPartCount; ++k)
                u[k] -= share * singles[i].right[k];
        }
    }
    const double g00 = dot(turnCoil(plane[0]), plane[0]);
    const double g01 = dot(turnCoil(plane[0]), plane[1]);
    const double g11 = dot(turnCoil(plane[1]), plane[1]);
    const double planeScale = 1.0 / (g00 * g11 - g01 * g01);
    std::array<PerPart<double>, 2> planeLeft{};
    for (std::size_t k = 0; k < networkPartCount; ++k) {
        const double sign = k == boostCoil ? -planeScale : planeScale;
        planeLeft[0][k] = sign * (g11 * plane[0][k] - g01 * plane[1][k]);
        planeLeft[1][k] = sign * (g00 * plane[1][k] - g01 * plane[0][k]);
    }

    std::array<double, decayCount> share{};
    double echo = 0.0;
    for (std::size_t i = 0; i < decayCount; ++i) {
        share[i] = output(singles[i].right);
        echo += share[i] * singles[i].drive;
    }
    for (std::size_t i = 0; i < 2; ++i) {
        const auto two = [&](auto &&valueOf) {
            return analog::math::pairOf(valueOf(2 * i), valueOf(2 * i + 1));
        };
        values_.share[i] = two([&](std::size_t j) { return share[j]; });
        values_.nextShare[i] = two([&](std::size_t j) { return share[j] * singles[j].pole; });
        values_.drive[i] = two([&](std::size_t j) { return singles[j].drive; });
        values_.nextDrive[i] = two([&](std::size_t j) { return singles[j].drive * singles[j].pole; });
        values_.poleSquared[i] = two([&](std::size_t j) { return singles[j].pole * singles[j].pole; });
    }
    values_.directAndEcho = analog::math::pairOf(network.direct, echo);
    values_.offset = analog::math::splat(outputOffset);
    // In the plane, choose the coordinates (last, before) of next = input - p0 last - p1 before:
    // last is the plane's input direction b, before is A b + p0 b.
    Matrix<2> a{};
    for (std::size_t column = 0; column < 2; ++column) {
        const PerPart<double> next = advance(plane[column], 0.0);
        for (std::size_t row = 0; row < 2; ++row)
            a[row][column] = dot(planeLeft[row], next);
    }
    const std::array<double, 2> b{dot(planeLeft[0], network.drive),
                                  dot(planeLeft[1], network.drive)};
    const std::array<double, 2> resonance{-(a[0][0] + a[1][1]),
                                          a[0][0] * a[1][1] - a[0][1] * a[1][0]};
    values_.resonancePole = analog::math::pairOf(resonance[0], resonance[1]);
    const std::array<double, 2> e{a[0][0] * b[0] + a[0][1] * b[1] + resonance[0] * b[0],
                                  a[1][0] * b[0] + a[1][1] * b[1] + resonance[0] * b[1]};
    const double pairScale = 1.0 / (b[0] * e[1] - b[1] * e[0]);

    std::array<PerPart<double>, networkPartCount> columns{}; // of the way back, in scaled histories
    for (std::size_t i = 0; i < decayCount; ++i)
        columns[i] = singles[i].right;
    for (std::size_t k = 0; k < networkPartCount; ++k) {
        columns[4][k] = b[0] * plane[0][k] + b[1] * plane[1][k];
        columns[5][k] = e[0] * plane[0][k] + e[1] * plane[1][k];
        for (std::size_t i = 0; i < decayCount; ++i)
            fromHistory_[i][k] = turnCoil(singles[i].right)[k] / singles[i].size;
        fromHistory_[4][k] = pairScale * (e[1] * planeLeft[0][k] - e[0] * planeLeft[1][k]);
        fromHistory_[5][k] = pairScale * (b[0] * planeLeft[1][k] - b[1] * planeLeft[0][k]);
    }
    values_.resonanceShare = analog::math::pairOf(output(columns[4]), output(columns[5]));

    // Check it all at once: the way there, one sample of the system, and the way back must be the
    // new form's own sample.
    double error = 0.0;
    for (std::size_t column = 0; column < networkPartCount; ++column) {
        const PerPart<double> next = advance(columns[column], 0.0);
        for (std::size_t row = 0; row < networkPartCount; ++row) {
            double expected = row == column && row < 4 ? singles[row].pole : 0.0;
            if (row == 4 && column >= 4)
                expected = -resonance[column - 4];
            if (row == 5 && column == 4)
                expected = 1.0;
            const double identity = dot(fromHistory_[row], columns[column]);
            error = std::max({error, std::abs(dot(fromHistory_[row], next) - expected),
                              std::abs(identity - (row == column ? 1.0 : 0.0))});
            if (!std::isfinite(identity))
                return false;
        }
    }
    for (std::size_t row = 0; row < networkPartCount; ++row)
        for (std::size_t k = 0; k < networkPartCount; ++k) {
            fromHistory_[row][k] /= network.root[k];
            toHistory_[k][row] = columns[row][k] * network.root[k];
        }
    return error <= acceptedError;
}

SteadyNetwork::State SteadyNetwork::fromHistory(const PartVolts &history) const noexcept {
    PartVolts state{};
    for (std::size_t i = 0; i < networkPartCount; ++i)
        for (std::size_t part = 0; part < networkPartCount; ++part)
            state[i] = addProduct(state[i], splat(fromHistory_[i][part]), history[part]);
    return {{state[0], state[1], state[2], state[3]}, state[4], state[5]};
}

PartVolts SteadyNetwork::toHistory(const State &state) const noexcept {
    const auto &z = state.decays;
    const PartVolts from{z[0], z[1], z[2], z[3], state.last, state.before};
    PartVolts history{};
    for (std::size_t part = 0; part < networkPartCount; ++part)
        for (std::size_t i = 0; i < networkPartCount; ++i)
            history[part] = addProduct(history[part], splat(toHistory_[part][i]), from[i]);
    return history;
}

void SteadyNetwork::process(State &state, const analog::math::FloatQuad *__restrict input,
                            analog::math::DoublePair *__restrict output,
                            int count) const noexcept {
    using analog::math::addScaled;
    using analog::math::scale;
    using analog::math::subtractScaled;
    const Values k = values_;
    State s = state;
    const auto twoSamples = [&](DoublePair x0, DoublePair x1, DoublePair *out)
                                __attribute__((always_inline)) {
        // The order matters for speed only: a multiply-add writes over the value it adds to, so the
        // inputs become the resonance's next values when nothing else needs them any more.
        const auto &z = s.decays;
        const auto addDecays = [&](DoublePair sum, const auto &share) {
            sum = addScaled<1>(addScaled<0>(sum, z[0], share[0]), z[1], share[0]);
            return addScaled<1>(addScaled<0>(sum, z[2], share[1]), z[3], share[1]);
        };
        const auto addResonance = [&](DoublePair sum, DoublePair last, DoublePair before) {
            return addScaled<1>(addScaled<0>(sum, last, k.resonanceShare), before, k.resonanceShare);
        };
        const DoublePair first = addScaled<0>(k.offset, x0, k.directAndEcho);
        const DoublePair second = addScaled<0>(k.offset, x1, k.directAndEcho);
        const DoublePair echo = scale<1>(x0, k.directAndEcho);
        out[0] = addResonance(addDecays(first, k.share), s.last, s.before);
        const DoublePair decayed = addDecays(second, k.nextShare);
        const auto decay = [&]<int lane>(DoublePair from, std::size_t i) {
            return addScaled<lane>(
                addScaled<lane>(scale<lane>(from, k.poleSquared[i]), x0, k.nextDrive[i]), x1,
                k.drive[i]);
        };
        s.decays = {decay.template operator()<0>(z[0], 0), decay.template operator()<1>(z[1], 0),
                    decay.template operator()<0>(z[2], 1), decay.template operator()<1>(z[3], 1)};
        const auto next = [&](DoublePair x, DoublePair last, DoublePair before) {
            return subtractScaled<0>(subtractScaled<1>(x, before, k.resonancePole), last,
                                     k.resonancePole);
        };
        const DoublePair middle = next(x0, s.last, s.before);
        out[1] = decayed + addResonance(echo, middle, s.last);
        s.before = middle;
        s.last = next(x1, middle, s.last);
    };
    for (int at = 0; at < count; at += 2)
        twoSamples(analog::math::lowPair(input[at / 2]), analog::math::highPair(input[at / 2]),
                   output + at);
    state = s;
}

} // namespace analog::pullteq_pa1
