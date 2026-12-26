// Modified by lolfireball, 2026-12-25, for TUBE EQ 1A; the original is by ClouDSP. See README.md.
#pragma once

#include "components/math/DoublePair.h"
#include "components/math/FloatQuad.h"
#include "devices/pullteq-pa1/PassiveNetwork.h"
#include "devices/pullteq-pa1/SteadyNetwork.h"
#include "devices/pullteq-pa1/TubeFeedbackAmp.h"

#include <array>
#include <cstddef>

namespace analog::pullteq_pa1 {

// The five pots.
enum Dial : std::size_t { lfBoostDial, lfAttenDial, hfBoostDial, bandwidthDial, hfAttenDial, dialCount };

// The front panel.
struct PanelSettings {
    std::array<double, dialCount> dials{}; // 0 to 10
    int lfPosition = 0;                    // positions index the tables in NetworkValues.h
    int hfBoostPosition = 0;
    int hfAttenPosition = 0;
    bool keyIn = true; // Out: every boost and cut acts as if it were at zero

    bool operator==(const PanelSettings &) const = default;
};

// The modelled hardware (see the spec, §2) in stereo: the S1+S2+S3 passive network and the S4-S6
// amplifier block, which contains the S6 output transformer (TubeFeedbackAmp.h).
class PullteqPa1 {
  public:
    static constexpr int maxRunSamples = TubeFeedbackAmp::maxRunSamples;
    // Controls are read and a moving network is set once per this many samples.
    static constexpr int controlInterval = 16;

    // sampleRate: of the oversampled signal.
    void prepare(double sampleRate) noexcept;
    // Silence, with every control at its setting.
    void reset() noexcept;
    void setPanel(const PanelSettings &panel) noexcept;

    // count (even, up to maxRunSamples) stereo frames, two in a quad. For output samples multiply by
    // outputScale(). A run that is not a multiple of controlInterval ends the current interval.
    void process(const analog::math::FloatQuad *input, analog::math::FloatQuad *output,
                 int count) noexcept;
    [[nodiscard]] double outputScale() const noexcept { return amp_.outputScale(); }

    // While the input is silent: true once the network has rung out (below limit, 1.0 = full scale).
    // What is left is dropped, and processSilence() does the same as process().
    [[nodiscard]] bool restNetwork(double limit) noexcept;
    void processSilence(analog::math::FloatQuad *output, int count) noexcept;
    // True once the amplifier is silent too.
    [[nodiscard]] bool restAmp(double limit) noexcept { return amp_.rest(limit); }

    // Whatever is not finite in the network ends up in the amplifier's low corner and stays there.
    [[nodiscard]] bool isFinite() const noexcept { return amp_.isFinite(); }

  private:
    void readControls(bool smooth) noexcept;
    void applyControls(NetworkControls controls) noexcept;
    [[nodiscard]] bool isFading() const noexcept { return fadeIndex_ < fadeLength_; }
    void processNetwork(const analog::math::FloatQuad *input, analog::math::DoublePair *drive,
                        int count) noexcept;
    void processMoving(const analog::math::FloatQuad *input, analog::math::DoublePair *drive,
                       int count) noexcept;
    void startMoving() noexcept;
    void stopMoving() noexcept;

    TubeFeedbackAmp amp_;

    // The controls.
    PanelSettings panel_;
    std::array<double, dialCount> smoothedDials_{};
    std::array<double, dialCount> dialValues_{}; // ohms and fractions at smoothedDials_
    bool dialsSettled_ = false;
    NetworkControls readControls_;
    NetworkControls appliedControls_;
    NetworkControls fadingControls_;
    double smoothingStep_ = 1.0;
    int fadeLength_ = 1;
    int fadeIndex_ = 1; // samples of the incoming network faded in; fadeLength_ and up when idle
    double fadeStep_ = 1.0;

    // The network while a control moves, and the outgoing one while a selector fades.
    PassiveNetwork network_;
    PassiveNetwork fadingNetwork_;
    NetworkState state_;
    NetworkState fadingState_;
    bool moving_ = false;

    // The network while nothing moves. The state and input of two samples ago are kept because the
    // moving form wants its last two states.
    SteadyNetwork steady_;
    bool hasSteadyForm_ = false;
    SteadyNetwork::State steadyState_;
    SteadyNetwork::State earlierState_;
    analog::math::FloatQuad lastInput_{};
};

} // namespace analog::pullteq_pa1
