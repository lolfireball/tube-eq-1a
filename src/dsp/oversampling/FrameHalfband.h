#pragma once

// lolfireball: the 2x halfband filters for stereo frames. The same filters as HIIR's (a polyphase
// pair of allpass chains), with two changes that keep the processor busy:
//
//  * Frames stay interleaved: a FloatQuad is two frames at the high rate, {L0, R0, L1, R1}, and the
//    two chains of both channels run in its four lanes. Nothing has to be shuffled in between.
//  * An allpass y = x1 + c (x - y1) waits for its own last output, and a chain of them waits for
//    each one in turn. Here every section works on a different sample at the same time (section k is
//    k samples behind), so none waits. The first and last samples of a run start and drain that
//    pipeline: at the end of a run every section has seen every sample, as in the plain order.
//
// Each section is in transposed form (one memory m: y = m + c x, m = x - c y), which needs no copies.

#include "components/math/FloatQuad.h"

#include <array>
#include <cmath>
#include <cstddef>

namespace analog::shared {

template <int CoefficientCount> class FrameHalfband {
    static_assert(CoefficientCount % 2 == 0);

  public:
    using Quad = analog::math::FloatQuad;

    void setCoefficients(const double *coefs) noexcept {
        for (std::size_t s = 0; s < sections; ++s) {
            const auto first = static_cast<float>(coefs[2 * s]);
            const auto second = static_cast<float>(coefs[2 * s + 1]);
            up_.coefs[s] = {first, first, second, second};
            down_.coefs[s] = {second, second, first, first};
        }
    }

    void clear() noexcept { up_.memory = down_.memory = {}; }

    // frames[i] = the two high-rate frames of sample i.
    void up(const float *left, const float *right, Quad *frames, int count) noexcept {
        run(up_, count, UpSource{left, right}, UpTarget{frames});
    }

    // frames[i] = the two high-rate frames that make sample i.
    void down(const Quad *frames, float *left, float *right, int count, float scale) noexcept {
        run(down_, count, DownSource{frames},
            DownTarget{left, right, analog::math::splatQuad(0.5f * scale)});
    }

    // True once a filter only turns silence into silence; what is left (below limit) is dropped.
    [[nodiscard]] bool restUp(float limit) noexcept { return rest(up_, limit); }
    [[nodiscard]] bool restDown(float limit) noexcept { return rest(down_, limit); }

  private:
    static constexpr std::size_t sections = CoefficientCount / 2;
    using Lanes = std::array<std::array<float, 4>, sections>;
    struct Filter {
        Lanes coefs{};
        Lanes memory{};
    };

    struct UpSource {
        const float *left, *right;
        [[gnu::always_inline]] Quad one(int i) const noexcept {
            return analog::math::repeatFrame(left[i], right[i]);
        }
        [[gnu::always_inline]] void four(int i, Quad *x) const noexcept {
            const Quad l = analog::math::loadQuad(left + i);
            const Quad r = analog::math::loadQuad(right + i);
            const Quad early = analog::math::zipLow(l, r);
            const Quad late = analog::math::zipHigh(l, r);
            x[0] = analog::math::lowHalves(early, early);
            x[1] = analog::math::highHalves(early, early);
            x[2] = analog::math::lowHalves(late, late);
            x[3] = analog::math::highHalves(late, late);
        }
    };
    struct UpTarget {
        Quad *frames;
        [[gnu::always_inline]] void one(int i, Quad y) const noexcept { frames[i] = y; }
        [[gnu::always_inline]] void four(int i, const Quad *y) const noexcept {
            for (int j = 0; j < 4; ++j)
                frames[i + j] = y[j];
        }
    };
    struct DownSource {
        const Quad *frames;
        [[gnu::always_inline]] Quad one(int i) const noexcept { return frames[i]; }
        [[gnu::always_inline]] void four(int i, Quad *x) const noexcept {
            for (int j = 0; j < 4; ++j)
                x[j] = frames[i + j];
        }
    };
    struct DownTarget { // the mean of the two chains
        float *left, *right;
        Quad half;
        [[gnu::always_inline]] Quad two(Quad a, Quad b) const noexcept {
            return (analog::math::lowHalves(a, b) + analog::math::highHalves(a, b)) * half;
        }
        [[gnu::always_inline]] void one(int i, Quad y) const noexcept {
            const Quad mean = two(y, y);
            left[i] = analog::math::firstOf(mean);
            right[i] = analog::math::secondOf(mean);
        }
        [[gnu::always_inline]] void four(int i, const Quad *y) const noexcept {
            const Quad early = two(y[0], y[1]);
            const Quad late = two(y[2], y[3]);
            analog::math::storeQuad(left + i, analog::math::evenOf(early, late));
            analog::math::storeQuad(right + i, analog::math::oddOf(early, late));
        }
    };

    // The samples between the sections and the section memories, in registers.
    struct Pipeline {
        Quad between[sections + 1];
        Quad memory[sections];
        Quad coef[sections];

        // Sections First to Last - 1, the last one first: each takes what the one before it made in
        // the step before.
        template <std::size_t First, std::size_t Last>
        [[gnu::always_inline]] void step() noexcept {
            if constexpr (First < Last) {
                constexpr std::size_t s = Last - 1;
                const Quad x = between[s];
                const Quad y = analog::math::addProduct(memory[s], coef[s], x);
                memory[s] = analog::math::subtractProduct(x, coef[s], y);
                between[s + 1] = y;
                step<First, s>();
            }
        }
        // One sample through one section after the other.
        template <std::size_t Section = 0> [[gnu::always_inline]] void pass() noexcept {
            if constexpr (Section < sections) {
                step<Section, Section + 1>();
                pass<Section + 1>();
            }
        }
        template <class Source, std::size_t Started = 0>
        [[gnu::always_inline]] void fill(const Source &source) noexcept {
            if constexpr (Started + 1 < sections) {
                between[0] = source.one(static_cast<int>(Started));
                step<0, Started + 1>();
                fill<Source, Started + 1>(source);
            }
        }
        template <class Target, std::size_t Done = 1>
        [[gnu::always_inline]] void drain(const Target &target, int from) noexcept {
            if constexpr (Done < sections) {
                step<Done, sections>();
                target.one(from, between[sections]);
                drain<Target, Done + 1>(target, from + 1);
            }
        }
    };

    template <class Source, class Target>
    [[gnu::always_inline]] static void run(Filter &filter, int count, const Source &source,
                                           const Target &target) noexcept {
        Pipeline p;
        for (std::size_t s = 0; s < sections; ++s) {
            p.memory[s] = analog::math::loadQuad(filter.memory[s].data());
            p.coef[s] = analog::math::loadQuad(filter.coefs[s].data());
        }
        constexpr int behind = static_cast<int>(sections) - 1;
        if (count <= behind) {
            for (int i = 0; i < count; ++i) {
                p.between[0] = source.one(i);
                p.pass();
                target.one(i, p.between[sections]);
            }
        } else {
            p.fill(source);
            int i = behind;
            for (; i + 4 <= count; i += 4) {
                Quad x[4], y[4];
                source.four(i, x);
                for (int j = 0; j < 4; ++j) {
                    p.between[0] = x[j];
                    p.template step<0, sections>();
                    y[j] = p.between[sections];
                }
                target.four(i - behind, y);
            }
            for (; i < count; ++i) {
                p.between[0] = source.one(i);
                p.template step<0, sections>();
                target.one(i - behind, p.between[sections]);
            }
            p.drain(target, count - behind);
        }
        for (std::size_t s = 0; s < sections; ++s)
            analog::math::storeQuad(filter.memory[s].data(), p.memory[s]);
    }

    [[nodiscard]] static bool isWithin(const Filter &filter, float limit) noexcept {
        bool within = true;
        for (const auto &section : filter.memory)
            for (const float value : section)
                within = within && std::abs(value) <= limit;
        return within;
    }
    [[nodiscard]] static bool rest(Filter &filter, float limit) noexcept {
        if (!isWithin(filter, limit))
            return false;
        filter.memory = {};
        return true;
    }

    Filter up_;
    Filter down_;
};

} // namespace analog::shared
