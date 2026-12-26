#pragma once

#include "components/math/DoublePair.h"
#include "components/math/FloatQuad.h"
#include "devices/pullteq-pa1/PassiveNetwork.h"

#include <array>
#include <cstddef>

namespace analog::pullteq_pa1 {

// lolfireball: the same network while no control moves. Then it is one fixed linear system with six
// states, and in the right coordinates those states hardly know each other: four decay on their own
// and two (the resonance) form a pair. A sample takes about 16 multiplications instead of 30, and
// gives the same output but for rounding.
//
// The coordinates are linear in the histories, so the state is converted without loss when the
// controls come to rest and when they start to move.
class SteadyNetwork {
  public:
    struct State {
        std::array<analog::math::DoublePair, 4> decays{};
        // The resonance: its last value and the one before.
        analog::math::DoublePair last{}, before{};
    };

    // Works the coordinates out: some 30 us on the MPC, once each time the controls come to rest.
    // False if they turn out too inexact to use, which happens at a few extreme settings in ten
    // thousand; PassiveNetwork then goes on as it is. outputOffset is added to every output.
    [[nodiscard]] bool prepare(const NetworkMatrix &network, double outputOffset) noexcept;

    [[nodiscard]] State fromHistory(const PartVolts &history) const noexcept;
    [[nodiscard]] PartVolts toHistory(const State &state) const noexcept;

    // count (even) stereo frames, two in a quad.
    void process(State &state, const analog::math::FloatQuad *input,
                 analog::math::DoublePair *output, int count) const noexcept;

  private:
    // What a sample needs. Two samples are done at once, so that no operation waits for the one of
    // the sample before: a decay goes from z to pole^2 z + pole drive x0 + drive x1, and the second
    // output hears the first input through the decays (echo).
    struct Values {
        // Of the decays, two in a pair.
        std::array<analog::math::DoublePair, 2> share;     // in the output
        std::array<analog::math::DoublePair, 2> nextShare; // share * pole
        std::array<analog::math::DoublePair, 2> drive;
        std::array<analog::math::DoublePair, 2> nextDrive; // drive * pole
        std::array<analog::math::DoublePair, 2> poleSquared;
        // Of the resonance: next = input - pole.left last - pole.right before.
        analog::math::DoublePair resonancePole;
        analog::math::DoublePair resonanceShare;
        analog::math::DoublePair directAndEcho;
        analog::math::DoublePair offset; // the same in both lanes
    } values_{};
    PerPart<PerPart<double>> fromHistory_{}; // one row per state of this form
    PerPart<PerPart<double>> toHistory_{};   // one column per state of this form
};

} // namespace analog::pullteq_pa1
