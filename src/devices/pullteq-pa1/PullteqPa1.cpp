// Modified by lolfireball, 2026-12-25, for TUBE EQ 1A; the original is by ClouDSP. See README.md.
// spec §2 signal flow, §3 controls, §4 S1-S6.
#include "devices/pullteq-pa1/PullteqPa1.h"

#include "devices/pullteq-pa1/AmpValues.h"
#include "devices/pullteq-pa1/AudioTaper.h"
#include "devices/pullteq-pa1/NetworkValues.h"

#include <algorithm>
#include <cmath>

namespace analog::pullteq_pa1 {

namespace {

using analog::math::DoublePair;
using analog::math::FloatQuad;
using analog::math::splat;

constexpr double smoothingSeconds = 0.02;
constexpr double settledDialDistance = 1.0e-4;
// spec §3 stepped selectors: a new position is crossfaded in over this time (see applyControls).
constexpr double selectorFadeSeconds = 0.015;
constexpr double dialMaximum = 10.0;

constexpr std::array<audio_taper::DialLaw, dialCount> dialLaws{
    audio_taper::monotoneLaw(audio_taper::lfBoostOhms),
    audio_taper::monotoneLaw(audio_taper::lfAttenOhms),
    audio_taper::monotoneLaw(audio_taper::hfBoostFractions),
    audio_taper::bandwidthLaw(network_values::bandwidthPotOhms),
    audio_taper::monotoneLaw(audio_taper::hfAttenFractions),
};

bool samePositions(const NetworkControls &a, const NetworkControls &b) noexcept {
    return a.lfPosition == b.lfPosition && a.hfBoostPosition == b.hfBoostPosition &&
           a.hfAttenPosition == b.hfAttenPosition;
}

void copyPositions(const NetworkControls &from, NetworkControls &to) noexcept {
    to.lfPosition = from.lfPosition;
    to.hfBoostPosition = from.hfBoostPosition;
    to.hfAttenPosition = from.hfAttenPosition;
}

// False for NaN.
bool areWithin(const PartVolts &volts, double limit) noexcept {
    const DoublePair most = splat(limit);
    analog::math::PairMask within = most <= most;
    for (const DoublePair value : volts)
        within = within & (analog::math::abs(value) <= most);
    return analog::math::bitsOf(within) == 3;
}

// Equal-gain smoothstep: weights sum to 1, so the mix never exceeds the louder setting, and the
// ramp starts and ends with zero slope.
double incomingWeight(double t) noexcept { return t * t * (3.0 - 2.0 * t); }

} // namespace

void PullteqPa1::prepare(double sampleRate) noexcept {
    amp_.prepare(PassiveNetwork::flatMidbandGain(), sampleRate);
    network_.prepare(amp_.driveScale(), sampleRate);
    smoothingStep_ = 1.0 - std::exp(-controlInterval / (smoothingSeconds * sampleRate));
    fadeLength_ = std::max(1, static_cast<int>(std::lround(selectorFadeSeconds * sampleRate)));
    fadeStep_ = 1.0 / fadeLength_;
    reset();
}

void PullteqPa1::reset() noexcept {
    amp_.reset();
    readControls(false);
    appliedControls_ = fadingControls_ = readControls_;
    network_.setControls(appliedControls_);
    fadeIndex_ = fadeLength_;
    state_ = fadingState_ = {};
    stopMoving();
    earlierState_ = {};
    lastInput_ = {};
}

void PullteqPa1::setPanel(const PanelSettings &panel) noexcept {
    if (panel == panel_)
        return;
    panel_ = panel;
    dialsSettled_ = false;
    if (!moving_)
        startMoving();
}

// spec §3: dial positions to circuit values. With the key OUT, every boost and
// attenuate control acts as if it were at zero (spec §3 IN/OUT key, Q2.5a).
void PullteqPa1::readControls(bool smooth) noexcept {
    if (dialsSettled_ && smooth)
        return;
    dialsSettled_ = true;
    for (std::size_t dial = 0; dial < dialCount; ++dial) {
        const bool forcedToZero = !panel_.keyIn && dial != bandwidthDial;
        const double target = forcedToZero ? 0.0 : std::clamp(panel_.dials[dial], 0.0, dialMaximum);
        const double distance = target - smoothedDials_[dial];
        if (smooth && distance == 0.0)
            continue;
        const bool settled = !smooth || std::abs(distance) < settledDialDistance;
        smoothedDials_[dial] = settled ? target : smoothedDials_[dial] + smoothingStep_ * distance;
        dialValues_[dial] = audio_taper::valueAtDial(dialLaws[dial], smoothedDials_[dial]);
        dialsSettled_ = dialsSettled_ && settled;
    }
    readControls_ = {.hfBoostFraction = dialValues_[hfBoostDial],
                     .hfAttenFraction = dialValues_[hfAttenDial],
                     .bandwidthOhms = dialValues_[bandwidthDial],
                     .lfAttenOhms = dialValues_[lfAttenDial],
                     .lfBoostOhms = dialValues_[lfBoostDial],
                     .lfPosition = panel_.lfPosition,
                     .hfBoostPosition = panel_.hfBoostPosition,
                     .hfAttenPosition = panel_.hfAttenPosition};
}

// spec §3 controls. The pots are smoothed in readControls. The stepped selectors (LF, HF boost
// and HF atten frequency) swap capacitors and inductor taps; an instant swap clicks under program
// (A/B, presets, automation), so a selector change is an equal-gain crossfade of fadeLength_
// samples from the outgoing network to the incoming one. Interpolating component values instead
// would sweep the peak through the frequencies in between. The second network runs only during
// the fade. Both start from the current branch states (physical quantities, as the hardware's
// switch keeps them), so the incoming one starts where the instant switch would.
// A selector change that arrives during a fade waits until it ends (no jump, latest value wins).
void PullteqPa1::applyControls(NetworkControls controls) noexcept {
    if (!samePositions(controls, appliedControls_)) {
        if (isFading()) {
            copyPositions(appliedControls_, controls);
        } else {
            fadingNetwork_ = network_;
            fadingControls_ = appliedControls_;
            fadingState_ = state_;
            fadeIndex_ = 0;
        }
    }
    if (controls != appliedControls_) {
        const bool switched = !samePositions(controls, appliedControls_);
        network_.setControls(controls);
        appliedControls_ = controls;
        if (switched)
            network_.takeOver(state_, fadingNetwork_);
    }
    if (!isFading())
        return;
    NetworkControls outgoing = controls;
    copyPositions(fadingControls_, outgoing);
    if (outgoing != fadingControls_) {
        fadingNetwork_.setControls(outgoing);
        fadingControls_ = outgoing;
    }
}

// From the steady form to the moving one, by doing the last two samples again.
void PullteqPa1::startMoving() noexcept {
    moving_ = true;
    if (!hasSteadyForm_)
        return;
    state_.now = steady_.toHistory(earlierState_);
    DoublePair done[2];
    network_.process(state_, &lastInput_, done, 2);
}

void PullteqPa1::stopMoving() noexcept {
    moving_ = false;
    hasSteadyForm_ = steady_.prepare(network_.matrix(), amp_.driveOffset());
    if (hasSteadyForm_)
        steadyState_ = steady_.fromHistory(state_.now);
}

// One control interval or less.
void PullteqPa1::processMoving(const FloatQuad *input, DoublePair *drive, int count) noexcept {
    network_.process(state_, input, drive, count);
    const DoublePair offset = splat(amp_.driveOffset());
    if (!isFading()) {
        for (int i = 0; i < count; ++i)
            drive[i] = drive[i] + offset;
        return;
    }
    DoublePair outgoing[controlInterval];
    fadingNetwork_.process(fadingState_, input, outgoing, count);
    for (int i = 0; i < count; ++i) {
        fadeIndex_ = std::min(fadeIndex_ + 1, fadeLength_);
        const double weight = incomingWeight(fadeIndex_ * fadeStep_);
        drive[i] = splat(1.0 - weight) * outgoing[i] + splat(weight) * drive[i] + offset;
    }
}

void PullteqPa1::processNetwork(const FloatQuad *input, DoublePair *drive, int count) noexcept {
    int done = 0;
    while (moving_ && done < count) {
        readControls(true);
        applyControls(readControls_);
        if (dialsSettled_ && !isFading() && appliedControls_ == readControls_) {
            stopMoving();
            break;
        }
        const int interval = std::min(controlInterval, count - done);
        processMoving(input + done / 2, drive + done, interval);
        done += interval;
    }
    if (done == count)
        return;
    if (!hasSteadyForm_) {
        network_.process(state_, input + done / 2, drive + done, count - done);
        for (int i = done; i < count; ++i)
            drive[i] = drive[i] + splat(amp_.driveOffset());
        return;
    }
    const int last = count - 2;
    steady_.process(steadyState_, input + done / 2, drive + done, last - done);
    earlierState_ = steadyState_;
    lastInput_ = input[last / 2];
    steady_.process(steadyState_, &lastInput_, drive + last, 2);
}

// spec §4 S1-S3 network, S3 step-up, then the S4-S6 amplifier block with the S6 transformer and the
// output loading (AmpValues.h).
void PullteqPa1::process(const FloatQuad *input, FloatQuad *output, int count) noexcept {
    DoublePair drive[maxRunSamples];
    processNetwork(input, drive, count);
    amp_.process(drive, output, count);
}

bool PullteqPa1::restNetwork(double limit) noexcept {
    if (moving_)
        return false;
    if (!areWithin(hasSteadyForm_ ? steady_.toHistory(steadyState_) : state_.now, limit))
        return false;
    state_ = {};
    steadyState_ = earlierState_ = {};
    lastInput_ = {};
    return true;
}

void PullteqPa1::processSilence(FloatQuad *output, int count) noexcept {
    amp_.processSilence(output, count);
}

} // namespace analog::pullteq_pa1
