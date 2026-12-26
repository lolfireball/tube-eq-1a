// Modified by lolfireball, 2026-12-25, for TUBE EQ 1A; the original is by ClouDSP. See README.md.
// spec §4 S4 (12AX7 stage, feedback at the cathodes), S5 (12AU7 stage): one closed
// loop; then S6 (S-217-D): low corner, flux gain and top end.
#include "devices/pullteq-pa1/TubeFeedbackAmp.h"

#include "devices/pullteq-pa1/AmpValues.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace analog::pullteq_pa1 {

namespace {

using analog::math::addProduct;
using analog::math::addScaled;
using analog::math::DoublePair;
using analog::math::FloatQuad;
using analog::math::lanesOf;
using analog::math::leftOf;
using analog::math::leftsOf;
using analog::math::loadPair;
using analog::math::rightsOf;
using analog::math::splat;
using analog::math::subtractProduct;
using analog::math::subtractScaled;

// The tube loop is solved to this fraction of full scale (-240 dBFS).
constexpr double relativeTolerance = 1.0e-12;
constexpr int maxIterations = 30;
constexpr double highestMatchRatio = 0.45;

constexpr double square(double x) noexcept { return x * x; }
constexpr double fourthPower(double x) noexcept { return square(square(x)); }
constexpr double eighthPower(double x) noexcept { return square(fourthPower(x)); }

// The units (TubeFeedbackAmp.h). The working point sits off centre by the imbalance; the curve's
// value and slope there are taken out, so the tubes have zero output and unit gain at rest.
struct Units {
    double drivePerVolt; // g, drive and h
    double fluxPerVolt;  // n and S
    double kappa;        // h per value of the bare curve
    double tube;         // flux per h, as if all of it were low
    double positiveSide; // b
    double negativeSide;
    double positiveLimit; // of h
    double negativeLimit;
    double restDrive;    // g at rest
    double restFeedback; // h at rest
    double lastStep;     // of Newton's rule, see solveTubeFully()

    Units() noexcept {
        using namespace amp_values;
        drivePerVolt = std::numbers::sqrt2 / tubeCurvatureVolts;
        fluxPerVolt = 2.0 / (fluxKneeVolts + fluxNegativeKneeVolts);
        positiveSide = 1.0 / eighthPower(tubeCurrentLimitVolts * drivePerVolt);
        negativeSide = 1.0 / eighthPower(tubeNegativeLimitVolts * drivePerVolt);
        restDrive = tubeImbalanceVolts * drivePerVolt;
        const double side = restDrive > 0.0 ? positiveSide : negativeSide;
        const double base = 1.0 + square(restDrive) + side * eighthPower(restDrive);
        const double root = std::sqrt(std::sqrt(std::sqrt(base)));
        const double slope = (1.0 + 0.75 * square(restDrive)) / (base * root);
        constexpr double feedback = loopDesensitivity - 1.0;
        kappa = feedback / slope;
        positiveLimit = kappa * tubeCurrentLimitVolts * drivePerVolt;
        negativeLimit = -kappa * tubeNegativeLimitVolts * drivePerVolt;
        restFeedback = kappa * restDrive / root;
        const double perOutputVolt = feedback * drivePerVolt;
        tube = fluxReferenceHz / outputLowCornerHz * fluxPerVolt / perOutputVolt;
        const double tolerance = relativeTolerance * fullScaleVolts * perOutputVolt;
        constexpr double largestBend = 0.256; // of the bare curve's second derivative: at g = 0.62
        lastStep = std::sqrt(tolerance / (0.5 * kappa * largestBend));
    }

    [[nodiscard]] double side(double g) const noexcept {
        return g < 0.0 ? negativeSide : positiveSide;
    }
};

// The bare curve g (1 + g^2 + b g^8)^(-1/8) is g / root, and its slope upper / (base root).
struct CurvePair {
    DoublePair base, root, upper;
};
CurvePair tubeCurve(const Units &units, DoublePair g) noexcept {
    using analog::math::sqrt;
    const DoublePair one = splat(1.0);
    const DoublePair side =
        select(g < splat(0.0), splat(units.negativeSide), splat(units.positiveSide));
    const DoublePair g2 = g * g;
    const DoublePair g4 = g2 * g2;
    const DoublePair base = one + g2 + side * g4 * g4;
    return {base, sqrt(sqrt(sqrt(base))), one + splat(0.75) * g2};
}

// h by Newton's rule on h - kappa curve(drive - h) = 0. The left side rises with h, with a slope of
// at least 1, and bends one way on each side of 0. So a step from any start ends beyond the answer
// (seen from 0) or on it, and every further step stays there and gets closer. The start is the
// answer for a straight curve that stops at its limits: one to three steps in deep overload.
//
// A step leaves an error of at most half the left side's largest second derivative times the step
// squared (Taylor). So the last step can be told by its size, without another one to prove it.
[[gnu::noinline]] DoublePair solveTubeFully(const Units &units, DoublePair drive) noexcept {
    const DoublePair kappa = splat(units.kappa);
    const DoublePair straight = splat(units.kappa / (1.0 + units.kappa)) * drive;
    DoublePair h =
        minPair(maxPair(straight, splat(units.negativeLimit)), splat(units.positiveLimit));
    for (int i = 0; i < maxIterations; ++i) {
        const DoublePair g = drive - h;
        const CurvePair curve = tubeCurve(units, g);
        const DoublePair step = (h * curve.root - kappa * g) * curve.base /
                                (curve.base * curve.root + kappa * curve.upper);
        h = h - step;
        if (analog::math::bitsOf(analog::math::abs(step) <= splat(units.lastStep)) == 3)
            break;
    }
    return h;
}

// The size S of the flux, with its two square roots.
struct FluxShape {
    double positiveWidth; // the knees' widths, squared
    double negativeWidth;

    explicit FluxShape(const Units &units) noexcept
        : positiveWidth(square(amp_values::fluxKneeWidthVolts * units.fluxPerVolt)),
          negativeWidth(square(amp_values::fluxNegativeKneeWidthVolts * units.fluxPerVolt)) {}

    // The two roots; S is their mean.
    [[nodiscard]] std::array<DoublePair, 2> roots(DoublePair n) const noexcept {
        const DoublePair below = n - splat(1.0);
        const DoublePair above = n + splat(1.0);
        return {analog::math::sqrt(below * below + splat(positiveWidth)),
                analog::math::sqrt(above * above + splat(negativeWidth))};
    }
    [[nodiscard]] DoublePair size(DoublePair n) const noexcept {
        const auto [below, above] = roots(n);
        return splat(0.5) * (below + above);
    }
    [[nodiscard]] double epsilon() const noexcept { return 0.25 * (negativeWidth - positiveWidth); }
};

// A row for the tube loop has g and the root's start (a straight line is enough), then the slope of
// the one step and the side's b. For the flux: S and the slope of its step. Their places are the
// drive and n + epsilon.
using TubeTable = StartTable<4, 6, 2>;
using FluxTable = StartTable<3, 3, 6>;
// Two samples share a row of the flux table, the one at the flux between them. So a row's parabola
// is laid out for places as far beyond its ends as the flux moves in one sample at +6 dBFS.
constexpr double fluxRowMargin = 0.005;
// Up to there the shared row is good for the solver's tolerance. In the usual run the drive stays
// within +-2^4, that is about +5 dBFS.
constexpr int usualDriveBits = 4;

// Terms of a parabola in x.
struct Parabola {
    double start, rise, bend;
};
// Through the values at middle - reach, middle and middle + reach.
Parabola parabolaThrough(const std::array<double, 3> &values, double middle, double reach) noexcept {
    const double slope = (values[2] - values[0]) / (2.0 * reach);
    const double bend = (values[2] - 2.0 * values[1] + values[0]) / (2.0 * reach * reach);
    return {values[1] - middle * (slope - middle * bend), slope - 2.0 * middle * bend, bend};
}
// The straight line through the values at middle - reach and middle + reach.
Parabola lineThrough(double low, double high, double middle, double reach) noexcept {
    const double slope = (high - low) / (2.0 * reach);
    return {0.5 * (low + high) - middle * slope, slope, 0.0};
}
// The three places for the smallest error over a width of 2, from the middle: cos(30 degrees).
constexpr double evenReach = 0.8660254037844386;

// solveTube() wants the curve's root times this.
double rootUnit(const Units &units) noexcept { return std::pow(units.kappa / 8.0, 1.0 / 9.0); }

} // namespace

struct TubeFeedbackAmp::Shared {
    Units units;
    FluxShape shape{units};
    TubeTable tube;
    FluxTable flux;

    Shared() noexcept {
        const double unit = rootUnit(units);
        tube.build([&](double from, double to) -> TubeTable::Row {
            struct Point {
                double g, root, slope;
            };
            const auto at = [&](double place) -> Point {
                const double g = place - leftOf(solveTubeFully(units, splat(place)));
                const CurvePair curve = tubeCurve(units, splat(g));
                const double root = leftOf(curve.root);
                const double slope = leftOf(curve.upper) / (leftOf(curve.base) * root);
                return {g, unit / root, units.tube / (1.0 + units.kappa * slope)};
            };
            // Where the start touches the exact values. Up to twice full scale the errors that the
            // step leaves of g and of the root have opposite signs and nearly cancel with these.
            const double middle = 0.5 * (from + to), half = 0.5 * (to - from);
            const bool quiet = std::abs(middle) < 20.0;
            const double gridReach = half * (quiet ? 0.48 : evenReach);
            const double rootReach = half * (quiet ? 0.05 : std::numbers::sqrt2 / 2.0);
            const Point centre = at(middle);
            const Parabola g = parabolaThrough(
                {at(middle - gridReach).g, centre.g, at(middle + gridReach).g}, middle, gridReach);
            const Parabola r = lineThrough(at(middle - rootReach).root, at(middle + rootReach).root,
                                           middle, rootReach);
            return {{{g.start, r.start}, {g.rise, r.rise}, {g.bend, r.bend},
                     {centre.slope, units.side(middle)}}};
        });
        flux.build([&](double from, double to) -> FluxTable::Row {
            const double middle = 0.5 * (from + to);
            const double reach = (0.5 * (to - from) + fluxRowMargin) * evenReach;
            std::array<double, 3> size{}, slope{};
            for (int i = 0; i < 3; ++i) {
                const auto [below, above] =
                    shape.roots(splat(middle + (i - 1) * reach - shape.epsilon()));
                size[i] = 0.5 * (leftOf(below) + leftOf(above));
                slope[i] = -1.0 / (2.0 * size[i] * leftOf(below) * leftOf(above));
            }
            const Parabola s = parabolaThrough(size, middle, reach);
            const Parabola l = parabolaThrough(slope, middle, reach);
            return {{{s.start, l.start}, {s.rise, l.rise}, {s.bend, l.bend}}};
        });
    }
};

const TubeFeedbackAmp::Shared &TubeFeedbackAmp::shared() noexcept {
    static const Shared shared; // built by the first constructor
    return shared;
}

TubeFeedbackAmp::TubeFeedbackAmp() noexcept : shared_(shared()) {
    for (std::size_t i = 0; i < tubePairs_.size(); ++i)
        tubePairs_[i] = shared_.tube.pair(i);
    for (std::size_t i = 0; i < fluxPairs_.size(); ++i)
        fluxPairs_[i] = shared_.flux.pair(i % 3);
}

void TubeFeedbackAmp::prepare(double midbandLoss, double sampleRate) noexcept {
    using namespace amp_values;
    const Units &units = shared_.units;
    const FluxShape &shape = shared_.shape;
    // Plan S4-S6 calibration: the small-signal gain of the whole device into its rated 600 ohm load
    // makes up for the network's loss.
    const double smallSignalGain = flatLevelTrim / midbandLoss;
    driveScale_ = loopDesensitivity * smallSignalGain * fullScaleVolts * units.drivePerVolt;
    driveOffset_ = units.restDrive + units.restFeedback;

    // spec S6 low corner (TPT one-pole).
    const double lowCornerStep = std::tan(std::numbers::pi * outputLowCornerHz / sampleRate);
    const double highPassGain = 1.0 / (1.0 + lowCornerStep);
    // The top end is prewarped at outputHighMatchHz instead of its corner, because the corner may
    // lie above Nyquist; the analog magnitude is then exact at outputHighMatchHz.
    const double matchHz = std::min(outputHighMatchHz, highestMatchRatio * sampleRate);
    const double integratorGain =
        outputHighCornerHz / matchHz * std::tan(std::numbers::pi * matchHz / sampleRate);
    const double lowPassGain = integratorGain / (1.0 + integratorGain);

    const double standingFlux =
        (standingFluxVolts + 0.5 * (fluxNegativeKneeVolts - fluxKneeVolts)) * units.fluxPerVolt;
    const double fluxGain = fluxGainPerVolt / units.fluxPerVolt; // per S
    const double lowStep = lowCornerStep * highPassGain;
    restLows_ = standingFlux + shape.epsilon();
    values_ = {
        .tubeAndLowStep = analog::math::pairOf(units.tube, lowStep),
        .lowStepTwiceAndPole = analog::math::pairOf(2.0 * lowStep, 1.0 - 2.0 * lowPassGain),
        .rootTerm = splat(9.0 * eighthPower(rootUnit(units))),
        .lowShift = splat(restLows_ - units.tube * units.restFeedback),
        .epsilon = splat(shape.epsilon()),
        .beta = splat(1.0 + 0.5 * (shape.positiveWidth + shape.negativeWidth)),
        .rest = splat(1.0 / fluxGain) - shape.size(splat(standingFlux)),
    };
    outputScale_ = -outputLowCornerHz / (fluxReferenceHz * units.fluxPerVolt) * highPassGain *
                   fluxGain * lowPassGain * outputLoadGain / fullScaleVolts;
    reset();
}

void TubeFeedbackAmp::reset() noexcept {
    state_ = {.lows = splat(restLows_)};
    loud_ = false;
}

bool TubeFeedbackAmp::rest(double limit) noexcept {
    // The low corner's state on the scale of the output, but for the flux gain (0.9 to 1.2).
    const double perSample = std::abs(outputScale_) * leftOf(values_.rest);
    const DoublePair left = analog::math::abs(state_.lows - splat(restLows_));
    if (analog::math::bitsOf(left <= splat(limit / perSample)) != 3)
        return false;
    reset();
    return true;
}

bool TubeFeedbackAmp::isFinite() const noexcept {
    constexpr double largest = std::numeric_limits<double>::max();
    return analog::math::bitsOf(analog::math::abs(state_.lows) <= splat(largest)) == 3 &&
           analog::math::bitsOf(analog::math::abs(state_.lastOutput) <= splat(largest)) == 3;
}

namespace {

// Both values of both channels from a row's parabola.
struct TwoPairs {
    DoublePair first, second;
};
[[gnu::always_inline]] inline TwoPairs startsAt(const double *const *pairs, RowOffsets row,
                                                DoublePair place) noexcept {
    const DoublePair left = addScaled<0>(
        pairAt(pairs[0], row.left),
        addScaled<0>(pairAt(pairs[1], row.left), pairAt(pairs[2], row.left), place), place);
    const DoublePair right = addScaled<1>(
        pairAt(pairs[0], row.right),
        addScaled<1>(pairAt(pairs[1], row.right), pairAt(pairs[2], row.right), place), place);
    return {leftsOf(left, right), rightsOf(left, right)};
}

} // namespace

// With the table's start for g and for the root r (unit times the curve's (1 + m)^(-1/8), m = g^2 +
// b g^8), the loop's residual h - kappa g (1 + m)^(-1/8) needs no root: r^8 (1 + m) / unit^8 is 1
// but for the table's error e, and the root of 1 + e is 1 + e / 8 to the last digits. The unit makes
// that
//   h - g r (9 unit^8 - r^8 (1 + m)).
// e is below 3e-5, which leaves an error below 1e-11 of the residual's terms, and the step takes
// that down by 20.
TubeFeedbackAmp::TubeSolution
TubeFeedbackAmp::solveTube(const Values &k, const double *const *table, const DoublePair &drive,
                           TableReach &reach) noexcept {
    const RowOffsets row = TubeTable::rowsAt(lanesOf(drive), reach);
    const DoublePair input = drive;
    const auto [g, r] = startsAt(table, row, input);
    const DoublePair left = pairAt(table[3], row.left), right = pairAt(table[3], row.right);
    const DoublePair h = input - g;
    const DoublePair g2 = g * g;
    const DoublePair g4 = g2 * g2;
    const DoublePair m = addProduct(g2, rightsOf(left, right) * g4, g4);
    const DoublePair r2 = r * r;
    const DoublePair r4 = r2 * r2;
    const DoublePair r8 = r4 * r4;
    return {h, addProduct(h, g * r, addProduct(r8 - k.rootTerm, r8, m)), leftsOf(left, right)};
}

// S + rest.
DoublePair TubeFeedbackAmp::solveFlux(const Values &k, const double *const *table, RowOffsets row,
                                      DoublePair flux) noexcept {
    const auto [size, slope] = startsAt(table, row, flux);
    const DoublePair n = flux - k.epsilon;
    const DoublePair squared = size * size;
    const DoublePair residual =
        addProduct(subtractProduct(squared - k.beta, n, n) * squared, flux, flux);
    return addProduct(size + k.rest, residual, slope);
}

// Four samples go through each stage together: every operation of one waits for the one before it,
// and the other three fill that time.
template <TubeFeedbackAmp::Run run>
bool TubeFeedbackAmp::runSamples(const DoublePair *__restrict drive, FloatQuad *__restrict output,
                                 int count) noexcept {
    const Values k = values_;
    const Shared &shared = shared_;
    const auto tubePairs = tubePairs_;
    const auto fluxPairs = fluxPairs_;
    State state = state_;
    TableReach driveReach = 0, fluxReach = 0;
    // Silence takes the solution that the other runs find for it, the same to the last digit.
    const DoublePair restingDrive = splat(driveOffset_);
    const TubeSolution resting = run == Run::silence
                                     ? solveTube(k, tubePairs.data(), restingDrive, driveReach)
                                     : TubeSolution{};
    const auto samples = [&]<int together>(int first) __attribute__((always_inline)) {
        TubeSolution tube[together];
        DoublePair high[together]; // the low corner's output, upside down
        DoublePair flux[together]; // n + epsilon
        DoublePair between[together / 2]; // flux between two samples
        DoublePair gain[together];
        TableReach reaches[together / 2] = {}; // of the drive, for each two samples
        for (int i = 0; i < together; ++i)
            tube[i] = run == Run::silence
                          ? resting
                          : solveTube(k, tubePairs.data(), drive[first + i], reaches[i / 2]);
        TableReach reach = 0;
        for (const TableReach one : reaches)
            reach |= one;
        driveReach |= reach;
        if (run == Run::loud && !TubeTable::isWithin<TubeTable::rangeBits>(reach)) [[unlikely]]
            for (int i = 0; i < together; ++i)
                if (!TubeTable::isWithin<TubeTable::rangeBits>(reaches[i / 2]))
                    tube[i] = {solveTubeFully(shared.units, drive[first + i]), splat(0.0),
                               splat(0.0)};
        for (int i = 0; i < together; ++i) {
            high[i] = addProduct(subtractScaled<0>(state.lows - k.lowShift, tube[i].start,
                                                   k.tubeAndLowStep),
                                 tube[i].residual, tube[i].slope);
            flux[i] = subtractScaled<1>(state.lows, high[i], k.tubeAndLowStep);
            state.lows = subtractScaled<0>(state.lows, high[i], k.lowStepTwiceAndPole);
            if (i % 2 == 0)
                between[i / 2] = state.lows;
        }
        TableReach fluxReaches[together / 2] = {};
        reach = 0;
        for (int i = 0; i < together; i += 2) {
            TableReach &pairReach = fluxReaches[i / 2];
            const RowOffsets both = FluxTable::rowsAt(lanesOf(between[i / 2]), pairReach);
            for (int j = 0; j < 2; ++j) {
                RowOffsets row = both;
                if constexpr (run == Run::loud) {
                    const RowOffsets own = FluxTable::rowsAt(lanesOf(flux[i + j]), pairReach);
                    row = TubeTable::isWithin<usualDriveBits>(reaches[i / 2]) ? both : own;
                }
                gain[i + j] = solveFlux(k, fluxPairs.data() + 3 * j, row, flux[i + j]);
            }
            reach |= pairReach;
        }
        fluxReach |= reach;
        if (run != Run::usual && !FluxTable::isWithin<FluxTable::rangeBits>(reach)) [[unlikely]]
            for (int i = 0; i < together; ++i)
                if (!FluxTable::isWithin<FluxTable::rangeBits>(fluxReaches[i / 2]))
                    gain[i] = shared.shape.size(flux[i] - k.epsilon) + k.rest;
        for (int i = 0; i < together; ++i) {
            const DoublePair input = high[i] * gain[i];
            state.lastOutput =
                addScaled<1>(input + state.lastInput, state.lastOutput, k.lowStepTwiceAndPole);
            state.lastInput = input;
            high[i] = state.lastOutput;
        }
        for (int i = 0; i < together; i += 2)
            output[(first + i) / 2] = analog::math::quadOf(high[i], high[i + 1]);
    };
    int i = 0;
    for (; i + 4 <= count; i += 4)
        samples.template operator()<4>(i);
    if (i < count)
        samples.template operator()<2>(i);
    state_ = state;
    return TubeTable::isWithin<usualDriveBits>(driveReach) &&
           FluxTable::isWithin<FluxTable::rangeBits>(fluxReach);
}

void TubeFeedbackAmp::process(const DoublePair *drive, FloatQuad *output, int count) noexcept {
    if (!loud_) {
        const State before = state_;
        if (runSamples<Run::usual>(drive, output, count))
            return;
        state_ = before;
    }
    loud_ = !runSamples<Run::loud>(drive, output, count);
}

void TubeFeedbackAmp::processSilence(FloatQuad *output, int count) noexcept {
    (void)runSamples<Run::silence>(nullptr, output, count);
}

} // namespace analog::pullteq_pa1
