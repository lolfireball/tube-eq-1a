// Modified by lolfireball, 2026-12-25, for TUBE EQ 1A; the original is by ClouDSP. See README.md.
#pragma once

#include "components/math/DoublePair.h"
#include "components/math/FloatQuad.h"

#include <array>
#include <cstddef>

namespace analog::pullteq_pa1 {

// Control values in circuit units, key IN. Positions index the tables in NetworkValues.h.
struct NetworkControls {
    double hfBoostFraction = 0.0; // 0 = wiper at N_M, 1 = wiper at N_IN
    double hfAttenFraction = 0.0; // 0 = wiper at N_X, 1 = wiper at N_M
    double bandwidthOhms = 0.0;
    double lfAttenOhms = 0.0;
    double lfBoostOhms = 0.0;
    int lfPosition = 3;
    int hfBoostPosition = 4;
    int hfAttenPosition = 2;

    bool operator==(const NetworkControls &) const = default;
};

// lolfireball: the network's memory, one number for each capacitor and the coil: the history volts
// of the trapezoidal rule, that is volts + step * amps with step = T / 2C (coil: 2L / T). The
// original keeps volts and amps apart, but the next sample depends on this sum only. The dials
// change no step, so the numbers stay valid while a dial moves.
enum NetworkPart : std::size_t { boostCap, hfAttenCap, lfAttenCap, lfBoostCap, loadCap, boostCoil };
inline constexpr std::size_t networkPartCount = 6;
template <class Value> using PerPart = std::array<Value, networkPartCount>;
using PartVolts = PerPart<analog::math::DoublePair>; // both channels

struct NetworkState {
    PartVolts now{};
    // One sample earlier. Volts and amps follow from the two, see PassiveNetwork::takeOver().
    PartVolts before{};
};

// One sample of the network as a matrix: next = matrix * state + drive * input, and
// output = share * state + direct * input. The history volts are divided by root = sqrt(2 step)
// here, which makes the matrix symmetric but for a sign between the coil and the others.
struct NetworkMatrix {
    // What a sample changes: matrix = 1 - loss. The coil's history changes sign: matrix = -1 - loss.
    PerPart<PerPart<double>> loss{};
    PerPart<double> drive{};
    PerPart<double> share{};
    double direct = 0.0;
    PerPart<double> root{};
};

// Spec §4 S1+S2+S3 as one linear network: nodal analysis with trapezoidal companion models.
//
// lolfireball: the original solves six nodes with an inverted 6 x 6 matrix. Three of them only join
// parts in series, so they are eliminated by hand, and three node volts are left to work out per
// sample. The same equations, hence the same samples.
class PassiveNetwork {
  public:
    // outputScale: what one volt at N_OUT becomes in the output.
    void prepare(double outputScale, double sampleRate) noexcept;
    void setControls(const NetworkControls &controls) noexcept;

    // count (even) stereo frames of input samples, two in a quad, to N_OUT volts * outputScale.
    void process(NetworkState &state, const analog::math::FloatQuad *input,
                 analog::math::DoublePair *output, int count) const noexcept;

    // Turns a state of `from` into one of this network: its capacitors and coil keep their volts
    // and amps when a selector puts other values in their place.
    void takeOver(NetworkState &state, const PassiveNetwork &from) const noexcept;

    [[nodiscard]] NetworkMatrix matrix() const noexcept;

    // N_OUT volts per volt of input in mid-band with every control at 0 (resistors only).
    [[nodiscard]] static double flatMidbandGain() noexcept;

  private:
    void setSelectors(const NetworkControls &controls) noexcept;

    // Volts of the nodes per volt of the input and of each history. The capacitor and the coil of
    // the HF boost branch are in series: boost is for the capacitor's volts less the coil's.
    template <class Volts> struct Sources {
        Volts input, boost, hfAtten, lfAtten, lfBoost, load;
    };
    using DoublePair = analog::math::DoublePair;
    // One sample, see process(). Two factors in a pair.
    struct Values {
        Sources<DoublePair> mainAndLow;
        Sources<double> out;
        DoublePair ampsPerInputAndBoost; // through the HF boost branch
        double ampsPerMain;
        DoublePair capAndCoilStep; // twice the steps
        DoublePair hfAttenLossAndGain;
        double lfAttenGain;
        double lfBoostGain;
        double loadGain;
    } values_{};

    double inputScale_ = 1.0; // source volts per volt of input, times outputScale
    double sampleRate_ = 88200.0;
    // What only the selectors change.
    int lfPosition_ = -1;
    int hfBoostPosition_ = -1;
    int hfAttenPosition_ = -1;
    PerPart<double> step_{};
    double boostOhms_ = 0.0; // of the HF boost branch without the bandwidth pot
    double hfAttenOhms_ = 0.0;
    double lfAttenConductance_ = 0.0;
    double lfBoostConductance_ = 0.0;
    double loadConductance_ = 0.0;
};

} // namespace analog::pullteq_pa1
