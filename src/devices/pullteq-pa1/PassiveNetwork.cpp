// Modified by lolfireball, 2026-12-25, for TUBE EQ 1A; the original is by ClouDSP. See README.md.
// spec §4 S1, S2 (node list), S3: the passive EQ network between its source and load.
#include "devices/pullteq-pa1/PassiveNetwork.h"

#include "devices/pullteq-pa1/NetworkValues.h"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <type_traits>

namespace analog::pullteq_pa1 {

namespace {

using analog::math::DoublePair;
using analog::math::pairOf;
using analog::math::splat;
namespace values = network_values;

constexpr double highestPrewarpRatio = 0.45;

struct Resonator {
    double henries;
    double farads;
};

// The trapezoidal rule moves a resonance down as it nears Nyquist and narrows it. These L and C
// put the digital peak back on the analog frequency and give the reactance its analog slope
// there, so the peak keeps its width; its height is set by the resistance and is unchanged.
Resonator prewarpResonance(double henries, double farads, double sampleRate) noexcept {
    const double resonanceHz = 1.0 / (2.0 * std::numbers::pi * std::sqrt(henries * farads));
    const double ratio = std::min(resonanceHz / sampleRate, highestPrewarpRatio);
    const double halfAngle = std::numbers::pi * ratio;
    const double cosine = std::cos(halfAngle);
    const double sincRatio = halfAngle / std::sin(halfAngle);
    return {henries * cosine * cosine, farads * sincRatio * sincRatio};
}

std::size_t position(int requested, std::size_t count) noexcept {
    return static_cast<std::size_t>(std::clamp(requested, 0, static_cast<int>(count) - 1));
}

// Mid-band resistances with every control at 0: N_OUT to ground, and N_M to ground.
double flatOutputShuntOhms() noexcept {
    return 1.0 / (1.0 / values::outputToLfNodeOhms + 1.0 / values::loadOhms);
}
double flatMainShuntOhms() noexcept {
    const double outputPath = values::lfAttenSeriesOhms + flatOutputShuntOhms();
    return 1.0 / (1.0 / values::hfAttenPotOhms + 1.0 / outputPath);
}

// Source volts per volt of input. The source is scaled so that a sample value is the voltage across
// the input terminals with every control flat, which is how a line level is read. The flat overall
// gain then does not depend on the generator's resistance, which only acts where a control changes
// the network's input impedance (mainly HF BOOST).
double lineLevelGain() noexcept {
    return values::inputTurnsRatio *
           (1.0 + values::sourceOhms / (values::hfBoostPotOhms + flatMainShuntOhms()));
}

} // namespace

double PassiveNetwork::flatMidbandGain() noexcept {
    const double outputShunt = flatOutputShuntOhms();
    const double outputPath = values::lfAttenSeriesOhms + outputShunt;
    const double mainShunt = flatMainShuntOhms();
    const double mainVolts = mainShunt / (values::sourceOhms + values::hfBoostPotOhms + mainShunt);
    return lineLevelGain() * mainVolts * outputShunt / outputPath;
}

void PassiveNetwork::prepare(double outputScale, double sampleRate) noexcept {
    // The network is linear, so the scale may as well go in at the front.
    inputScale_ = lineLevelGain() * outputScale;
    sampleRate_ = sampleRate;
    lfPosition_ = hfBoostPosition_ = hfAttenPosition_ = -1;
    setControls(NetworkControls{});
}

// The parts behind the selectors.
void PassiveNetwork::setSelectors(const NetworkControls &controls) noexcept {
    lfPosition_ = controls.lfPosition;
    hfBoostPosition_ = controls.hfBoostPosition;
    hfAttenPosition_ = controls.hfAttenPosition;
    const std::size_t lf = position(lfPosition_, values::lfPositionsHz.size());
    const std::size_t hfB = position(hfBoostPosition_, values::hfBoostPositionsHz.size());
    const std::size_t hfA = position(hfAttenPosition_, values::hfAttenPositionsHz.size());

    const double samplePeriod = 1.0 / sampleRate_;
    const auto capacitorStep = [&](double farads) { return samplePeriod / (2.0 * farads); };
    const Resonator resonator =
        prewarpResonance(values::hfTapHenries[hfB], values::hfBoostFarads[hfB], sampleRate_);
    step_[boostCap] = capacitorStep(resonator.farads);
    step_[boostCoil] = 2.0 * resonator.henries / samplePeriod;
    step_[hfAttenCap] = capacitorStep(values::hfAttenFarads[hfA]);
    step_[lfAttenCap] = capacitorStep(values::lfAttenFarads[lf]);
    step_[lfBoostCap] = capacitorStep(values::lfBoostFarads[lf]);
    step_[loadCap] = capacitorStep(values::loadFarads);

    // A branch is a conductance and a history: amps = (volts - history) / (its ohms + its steps).
    boostOhms_ = values::hfTapOhms[hfB] + step_[boostCoil] + step_[boostCap];
    hfAttenOhms_ = values::hfAttenSeriesOhms[hfA] + step_[hfAttenCap];
    lfAttenConductance_ = 1.0 / (values::lfAttenCapOhms[lf] + step_[lfAttenCap]);
    lfBoostConductance_ = 1.0 / (values::lfBoostCapOhms[lf] + step_[lfBoostCap]);
    loadConductance_ = 1.0 / step_[loadCap];

    values_.capAndCoilStep = pairOf(2.0 * step_[boostCap], 2.0 * step_[boostCoil]);
    values_.lfAttenGain = 2.0 * step_[lfAttenCap] * lfAttenConductance_;
    values_.lfBoostGain = 2.0 * step_[lfBoostCap] * lfBoostConductance_;
    values_.loadGain = 2.0 * step_[loadCap] * loadConductance_;
}

// Spec node names: N_IN, N_W (HF boost wiper), N_M (main), N_HW (HF atten wiper), N_OUT, N_X (low).
//   N_IN - N_W - N_M        source and upper part of the boost pot; its lower part, and the boost
//                           branch (coil, capacitor, bandwidth pot) beside that
//   N_M - N_HW - N_X        upper part of the atten pot; its lower part, and hfAttenCap beside that
//   N_M - N_OUT             lfAttenCap beside the LF ATTEN pot
//   N_OUT - N_X, N_X - ground     lfBoostCap and the LF BOOST pot to ground
//   N_OUT - ground          load, loadCap beside it
// N_IN, N_W and N_HW have two neighbours each and are eliminated, with the fractions multiplied out:
// a division takes as long as ten other operations. All sums are of positive terms, so nothing
// cancels.
void PassiveNetwork::setControls(const NetworkControls &controls) noexcept {
    if (controls.lfPosition != lfPosition_ || controls.hfBoostPosition != hfBoostPosition_ ||
        controls.hfAttenPosition != hfAttenPosition_)
        setSelectors(controls);
    const double boost = std::clamp(controls.hfBoostFraction, 0.0, 1.0);
    const double atten = std::clamp(controls.hfAttenFraction, 0.0, 1.0);
    constexpr double end = values::potEndOhms;

    const double boostUpper = values::sourceOhms + (1.0 - boost) * values::hfBoostPotOhms + end;
    const double boostLower = boost * values::hfBoostPotOhms + end;
    const double boostBranch = boostOhms_ + controls.bandwidthOhms;
    const double attenUpper = (1.0 - atten) * values::hfAttenPotOhms + end;
    const double attenLower = atten * values::hfAttenPotOhms + end;
    const double lfAttenOhms = controls.lfAttenOhms + values::lfAttenSeriesOhms;
    const double lfBoostOhms = controls.lfBoostOhms + end;
    // The two pots with a wiper, each a star of three resistances, and the other two pots: four
    // reciprocals out of one division.
    const double boostStar = boostUpper * (boostBranch + boostLower) + boostLower * boostBranch;
    const double attenStar = attenUpper * (hfAttenOhms_ + attenLower) + attenLower * hfAttenOhms_;
    const double stars = boostStar * attenStar;
    const double lfPots = lfAttenOhms * lfBoostOhms;
    const double perAll = 1.0 / (stars * lfPots);
    const double perStars = perAll * lfPots;
    const double perLfPots = perAll * stars;
    const double perBoostStar = perStars * attenStar;
    const double perAttenStar = perStars * boostStar;

    // Conductances between N_M, N_OUT, N_X and ground. The source behind N_M counts as ground.
    const double mainToGround = (boostBranch + boostLower) * perBoostStar;
    const double mainToLow = (hfAttenOhms_ + attenLower) * perAttenStar;
    const double mainToOut = perLfPots * lfBoostOhms + lfAttenConductance_;
    constexpr double outToLow = 1.0 / values::outputToLfNodeOhms;
    const double lowToGround = perLfPots * lfAttenOhms + lfBoostConductance_;
    const double outToGround = 1.0 / values::loadOhms + loadConductance_;
    // Amps into N_M per volt behind the boost branch, and from N_X to N_M per volt of hfAttenCap.
    const double boostShare = boostLower * perBoostStar;
    const double attenShare = attenLower * perAttenStar;

    // The inverse of the nodes' 3 x 3 matrix: volts of one node per amp into another.
    const double low = lowToGround + mainToLow + outToLow;
    const double out = outToGround + mainToOut + outToLow;
    const double mm = (outToGround + mainToOut) * low + outToLow * (lowToGround + mainToLow);
    const double mo = mainToOut * low + mainToLow * outToLow;
    const double ml = mainToLow * out + mainToOut * outToLow;
    const double ol = outToLow * (mainToGround + mainToLow + mainToOut) + mainToLow * mainToOut;
    const double oo = (mainToGround + mainToOut) * low + mainToLow * (lowToGround + outToLow);
    const double ll = (mainToGround + mainToLow) * out + mainToOut * (outToGround + outToLow);
    const double scale = 1.0 / (mainToGround * mm + outToGround * mo + lowToGround * ml);

    // Volts per amp into N_M, N_X and N_OUT, times the amps that a source sends there.
    const double inputAmps = scale * inputScale_ * mainToGround;
    const auto volts = [&](auto perMain, auto perLow, auto perOut) -> Sources<decltype(perMain)> {
        const auto times = [](auto a, double b) {
            if constexpr (std::is_same_v<decltype(a), double>)
                return a * b;
            else
                return a * splat(b);
        };
        return {.input = times(perMain, inputAmps),
                .boost = times(perMain, scale * boostShare),
                .hfAtten = times(perMain - perLow, scale * attenShare),
                .lfAtten = times(perMain - perOut, scale * lfAttenConductance_),
                .lfBoost = times(perLow, scale * lfBoostConductance_),
                .load = times(perOut, scale * loadConductance_)};
    };
    Values &k = values_;
    k.mainAndLow = volts(pairOf(mm, ml), pairOf(ml, ll), pairOf(mo, ol));
    k.out = volts(mo, ol, oo);
    k.ampsPerInputAndBoost =
        pairOf(boostShare * inputScale_, (boostUpper + boostLower) * perBoostStar);
    k.ampsPerMain = boostShare;
    const double attenStep = 2.0 * step_[hfAttenCap] * perAttenStar;
    k.hfAttenLossAndGain = pairOf(attenStep * (attenUpper + attenLower), attenStep * attenLower);
}

void PassiveNetwork::process(NetworkState &state, const analog::math::FloatQuad *input,
                             DoublePair *output, int count) const noexcept {
    using analog::math::addProduct;
    using analog::math::addScaled;
    using analog::math::scale;
    using analog::math::subtractProduct;
    using analog::math::subtractScaled;
    const Values &k = values_;
    PartVolts s = state.now;
    const auto sample = [&](DoublePair in) {
        const DoublePair boost = s[boostCap] - s[boostCoil];
        const auto &ml = k.mainAndLow;
        // Two sums side by side, so that fewer operations wait for each other.
        const auto mainOrLow = [&]<int lane>() {
            DoublePair a = scale<lane>(s[hfAttenCap], ml.hfAtten);
            a = addScaled<lane>(a, s[lfAttenCap], ml.lfAtten);
            a = addScaled<lane>(a, s[lfBoostCap], ml.lfBoost);
            DoublePair b = scale<lane>(in, ml.input);
            b = addScaled<lane>(b, s[loadCap], ml.load);
            b = subtractScaled<lane>(b, boost, ml.boost);
            return a + b;
        };
        const DoublePair main = mainOrLow.template operator()<0>();
        const DoublePair low = mainOrLow.template operator()<1>();
        DoublePair a = s[hfAttenCap] * splat(k.out.hfAtten);
        a = addProduct(a, s[lfAttenCap], splat(k.out.lfAtten));
        a = addProduct(a, s[lfBoostCap], splat(k.out.lfBoost));
        DoublePair b = in * splat(k.out.input);
        b = addProduct(b, s[loadCap], splat(k.out.load));
        b = subtractProduct(b, boost, splat(k.out.boost));
        const DoublePair out = a + b;

        // Every history goes on by twice its step times the amps; the coil's changes sign too.
        const DoublePair boostAmps = subtractProduct(
            subtractScaled<1>(scale<0>(in, k.ampsPerInputAndBoost), boost, k.ampsPerInputAndBoost),
            main, splat(k.ampsPerMain));
        s[boostCap] = addScaled<0>(s[boostCap], boostAmps, k.capAndCoilStep);
        s[boostCoil] = scale<1>(boostAmps, k.capAndCoilStep) - s[boostCoil];
        s[hfAttenCap] =
            addScaled<1>(subtractScaled<0>(s[hfAttenCap], s[hfAttenCap], k.hfAttenLossAndGain),
                         main - low, k.hfAttenLossAndGain);
        s[lfAttenCap] =
            addProduct(s[lfAttenCap], (main - out) - s[lfAttenCap], splat(k.lfAttenGain));
        s[lfBoostCap] = addProduct(s[lfBoostCap], low - s[lfBoostCap], splat(k.lfBoostGain));
        s[loadCap] = addProduct(s[loadCap], out - s[loadCap], splat(k.loadGain));
        return out;
    };
    for (int i = 0; i < count; i += 2) {
        output[i] = sample(analog::math::lowPair(input[i / 2]));
        if (i + 2 == count)
            state.before = s;
        output[i + 1] = sample(analog::math::highPair(input[i / 2]));
    }
    state.now = s;
}

// Of a capacitor, now - before = 2 step amps, so step * amps is half the difference and the volts
// are the mean. The coil's history changes sign with every sample: the other way round.
void PassiveNetwork::takeOver(NetworkState &state, const PassiveNetwork &from) const noexcept {
    for (std::size_t part = 0; part < networkPartCount; ++part) {
        const DoublePair mean = splat(0.5) * (state.now[part] + state.before[part]);
        const DoublePair difference = splat(0.5) * (state.now[part] - state.before[part]);
        const DoublePair ratio = splat(step_[part] / from.step_[part]);
        if (part == boostCoil) {
            const DoublePair stepAmps = ratio * mean;
            state.now[part] = stepAmps + difference;
            state.before[part] = stepAmps - difference;
        } else {
            const DoublePair stepAmps = ratio * difference;
            state.now[part] = mean + stepAmps;
            state.before[part] = mean - stepAmps;
        }
    }
}

// The same sample as in process(), written out for one source at a time.
NetworkMatrix PassiveNetwork::matrix() const noexcept {
    const Values &k = values_;
    NetworkMatrix m;
    for (std::size_t part = 0; part < networkPartCount; ++part)
        m.root[part] = std::sqrt(2.0 * step_[part]);
    struct Nodes {
        double main, low, out;
    };
    const auto nodes = [](DoublePair mainAndLow, double out) -> Nodes {
        return {analog::math::leftOf(mainAndLow), analog::math::rightOf(mainAndLow), out};
    };
    // What each history loses in a sample, from the node volts and the amps that a source sends
    // straight through the boost branch.
    const auto lossOf = [&](const Nodes &v, double boostAmps) -> PerPart<double> {
        const double amps = 2.0 * (boostAmps - k.ampsPerMain * v.main);
        return {-amps * step_[boostCap],
                -analog::math::rightOf(k.hfAttenLossAndGain) * (v.main - v.low),
                -k.lfAttenGain * (v.main - v.out),
                -k.lfBoostGain * v.low,
                -k.loadGain * v.out,
                -amps * step_[boostCoil]};
    };
    const auto &ml = k.mainAndLow;
    const Nodes boost = nodes(ml.boost, k.out.boost);
    const PerPart<Nodes> perPart{Nodes{-boost.main, -boost.low, -boost.out},
                                 nodes(ml.hfAtten, k.out.hfAtten),
                                 nodes(ml.lfAtten, k.out.lfAtten),
                                 nodes(ml.lfBoost, k.out.lfBoost),
                                 nodes(ml.load, k.out.load),
                                 boost};
    const double ampsPerBoost = analog::math::rightOf(k.ampsPerInputAndBoost);
    const PerPart<double> ownLoss{0.0, analog::math::leftOf(k.hfAttenLossAndGain), k.lfAttenGain,
                                  k.lfBoostGain, k.loadGain, 0.0};
    for (std::size_t j = 0; j < networkPartCount; ++j) {
        const double boostAmps =
            j == boostCap ? -ampsPerBoost : j == boostCoil ? ampsPerBoost : 0.0;
        const PerPart<double> loss = lossOf(perPart[j], boostAmps);
        for (std::size_t i = 0; i < networkPartCount; ++i)
            m.loss[i][j] = (loss[i] + (i == j ? ownLoss[i] : 0.0)) * m.root[j] / m.root[i];
        m.share[j] = perPart[j].out * m.root[j];
    }
    const PerPart<double> gained = lossOf(nodes(ml.input, k.out.input),
                                          analog::math::leftOf(k.ampsPerInputAndBoost));
    for (std::size_t i = 0; i < networkPartCount; ++i)
        m.drive[i] = -gained[i] / m.root[i];
    m.direct = k.out.input;
    return m;
}

} // namespace analog::pullteq_pa1
