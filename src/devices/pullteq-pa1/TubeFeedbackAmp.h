// Modified by lolfireball, 2026-12-25, for TUBE EQ 1A; the original is by ClouDSP. See README.md.
#pragma once

#include "components/math/DoublePair.h"
#include "components/math/FloatQuad.h"
#include "devices/pullteq-pa1/AmpTables.h"

namespace analog::pullteq_pa1 {

// Spec S4-S6 as one block: the two tube stages inside the feedback loop, then the S-217-D output
// transformer as a high-pass whose flux sets a small gain, and its top end.
//
// With x the input volts, v the loop's output, G the gain and D the loop desensitivity:
//   tube loop     v = tube(D G x - (D - 1) v)          no memory
//   low corner    e = v high-passed at outputLowCornerHz, low = v - e
//   flux          u = low * fluxReferenceHz / outputLowCornerHz + standing flux
//   flux gain     y = e * (1 + c (E(u) - E(q0)))       E in AmpValues.h
//   top end       a one-pole low-pass
// tube(d) is the curve w / (1 + c w^2 + w^8)^(1/8), w = d / limit, shifted by the imbalance: nearly
// straight with a small cubic term, then a firm limit, another one for each side.
//
// lolfireball: the same equations with every constant factor moved out of the way, so that they
// take as few operations as possible. What is left, for each sample:
//   tube loop     h = kappa g (1 + g^2 + b g^8)^(-1/8)  with  g = drive - h
//   low corner    d = tube h - q,   n = q + middle + s d,   q += 2 s d
//   flux gain     y = d (S + rest),   S^4 - S^2 (n^2 + beta) + (n + epsilon)^2 = 0
//   top end       out = y + (y before) + pole * (out before)
// g is the tube's grid drive in units of its curvature, drive the input and h the feedback in the
// same units; n is the flux in units of half the distance between the flux knees. S is then
// (sqrt((n - 1)^2 + a) + sqrt((n + 1)^2 + b)) / 2, the size E.
//
// Both equations are solved by one Newton step from a table's start (AmpTables.h). Within the
// tables, up to about 17 dB above full scale, it ends closer than the original solver's tolerance.
// Beyond, as many Newton steps as it takes and the two square roots do it.
//
// The low corner is worked out upside down (tube h is subtracted from its state), which saves an
// operation; outputScale() is negative to make up for it.
class TubeFeedbackAmp {
  public:
    static constexpr int maxRunSamples = 128;

    TubeFeedbackAmp() noexcept;

    // midbandLoss: what the network and its source leave of the signal with every control at 0.
    void prepare(double midbandLoss, double sampleRate) noexcept;
    void reset() noexcept;

    // The drive for a network output of x (1.0 = full scale) is x * driveScale() + driveOffset().
    [[nodiscard]] double driveScale() const noexcept { return driveScale_; }
    [[nodiscard]] double driveOffset() const noexcept { return driveOffset_; }
    // Output samples are what process() gives times this.
    [[nodiscard]] double outputScale() const noexcept { return outputScale_; }

    // count (even, up to maxRunSamples) stereo frames of drive, to output frames, two in a quad.
    void process(const analog::math::DoublePair *drive, analog::math::FloatQuad *output,
                 int count) noexcept;
    // The same for drive that stays at driveOffset().
    void processSilence(analog::math::FloatQuad *output, int count) noexcept;
    // True once silence gives silence; what is left (below limit, 1.0 = full scale) is dropped.
    [[nodiscard]] bool rest(double limit) noexcept;
    [[nodiscard]] bool isFinite() const noexcept;

  private:
    // The constants of the equations above: factors, two in a pair, and terms, the same in both
    // lanes.
    struct Values {
        analog::math::DoublePair tubeAndLowStep;      // tube and s
        analog::math::DoublePair lowStepTwiceAndPole; // 2 s and pole
        analog::math::DoublePair rootTerm;            // see solveTube()
        analog::math::DoublePair lowShift, epsilon, beta, rest;
    };
    struct State {
        analog::math::DoublePair lows{};      // q of the low corner, moved by a constant: at rest
                                              // it is n + epsilon
        analog::math::DoublePair lastInput{}; // of the top end
        analog::math::DoublePair lastOutput{};
    };
    // Units, tables and the full solvers: the same for every amplifier, so built once and shared.
    struct Shared;
    [[nodiscard]] static const Shared &shared() noexcept;

    // The tube loop: h is start - residual * slope / tube. The low corner puts it together.
    struct TubeSolution {
        analog::math::DoublePair start, residual, slope;
    };
    // drive: where it is in memory, because its lanes also go to the integer side from there.
    [[gnu::always_inline]] static TubeSolution
    solveTube(const Values &k, const double *const *table, const analog::math::DoublePair &drive,
              TableReach &reach) noexcept;
    [[gnu::always_inline]] static analog::math::DoublePair
    solveFlux(const Values &k, const double *const *table, RowOffsets row,
              analog::math::DoublePair flux) noexcept;

    // usual: every solution comes from the tables. loud: any level, the same samples where the usual
    // run would do, but slower.
    enum class Run { usual, loud, silence };
    // Whether the usual run is enough. If it was one and is not, its samples are wrong and the state
    // must be put back.
    template <Run run>
    [[nodiscard]] bool runSamples(const analog::math::DoublePair *__restrict drive,
                                  analog::math::FloatQuad *__restrict output, int count) noexcept;

    const Shared &shared_;
    // The pairs of the tables' first rows, kept because the compiler, when it sees that they are
    // neighbours, loads two at once, which small processors do slowly. The flux table's are there
    // twice, for two samples that share a row: loading it again is cheaper than keeping a copy.
    std::array<const double *, 4> tubePairs_{};
    std::array<const double *, 6> fluxPairs_{};
    Values values_{};
    double driveScale_ = 1.0;
    double driveOffset_ = 0.0;
    double outputScale_ = 1.0;
    double restLows_ = 0.0;
    State state_;
    bool loud_ = false; // the last run was; music that is loud stays so for a while
};

} // namespace analog::pullteq_pa1
