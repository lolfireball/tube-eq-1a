// Modified by lolfireball, 2026-12-25, for TUBE EQ 1A; the original is by ClouDSP. See README.md.
#pragma once

#include <cstdint>

// Two doubles (left, right) processed as one SSE2 register on x64, one NEON register on 64-bit ARM
// (added for lolfireball), as two scalars elsewhere.
// Every operation is the IEEE operation the scalar code uses (add, mul, div, sqrt are correctly
// rounded in both forms).

#if defined(_M_X64) || defined(__x86_64__)
#include <emmintrin.h>
#define ANALOG_DOUBLE_PAIR_SSE2 1
#elif defined(__aarch64__)
#include <arm_neon.h>
#define ANALOG_DOUBLE_PAIR_NEON 1
#else
#include <cmath>
#endif

namespace analog::math {

#if defined(ANALOG_DOUBLE_PAIR_SSE2)

struct DoublePair {
    __m128d v;
};

inline DoublePair pairOf(double left, double right) noexcept { return {_mm_set_pd(right, left)}; }
inline DoublePair splat(double value) noexcept { return {_mm_set1_pd(value)}; }
inline double leftOf(DoublePair a) noexcept { return _mm_cvtsd_f64(a.v); }
inline double rightOf(DoublePair a) noexcept { return _mm_cvtsd_f64(_mm_unpackhi_pd(a.v, a.v)); }

inline DoublePair operator+(DoublePair a, DoublePair b) noexcept { return {_mm_add_pd(a.v, b.v)}; }
inline DoublePair operator-(DoublePair a, DoublePair b) noexcept { return {_mm_sub_pd(a.v, b.v)}; }
inline DoublePair operator*(DoublePair a, DoublePair b) noexcept { return {_mm_mul_pd(a.v, b.v)}; }
inline DoublePair operator/(DoublePair a, DoublePair b) noexcept { return {_mm_div_pd(a.v, b.v)}; }
inline DoublePair sqrt(DoublePair a) noexcept { return {_mm_sqrt_pd(a.v)}; }
inline DoublePair abs(DoublePair a) noexcept { return {_mm_andnot_pd(_mm_set1_pd(-0.0), a.v)}; }

// Lane masks: all bits set where true.
struct PairMask {
    __m128d v;
};
inline PairMask operator<(DoublePair a, DoublePair b) noexcept { return {_mm_cmplt_pd(a.v, b.v)}; }
inline PairMask operator<=(DoublePair a, DoublePair b) noexcept { return {_mm_cmple_pd(a.v, b.v)}; }
inline PairMask operator&(PairMask a, PairMask b) noexcept { return {_mm_and_pd(a.v, b.v)}; }
// Bit 0 = left lane, bit 1 = right lane.
inline int bitsOf(PairMask m) noexcept { return _mm_movemask_pd(m.v); }
// m ? a : b per lane.
inline DoublePair select(PairMask m, DoublePair a, DoublePair b) noexcept {
    return {_mm_or_pd(_mm_and_pd(m.v, a.v), _mm_andnot_pd(m.v, b.v))};
}

#elif defined(ANALOG_DOUBLE_PAIR_NEON) // lolfireball: one NEON register on 64-bit ARM

struct DoublePair {
    float64x2_t v;
};

inline DoublePair pairOf(double left, double right) noexcept {
    return {vcombine_f64(vdup_n_f64(left), vdup_n_f64(right))};
}
inline DoublePair splat(double value) noexcept { return {vdupq_n_f64(value)}; }
inline double leftOf(DoublePair a) noexcept { return vgetq_lane_f64(a.v, 0); }
inline double rightOf(DoublePair a) noexcept { return vgetq_lane_f64(a.v, 1); }

inline DoublePair operator+(DoublePair a, DoublePair b) noexcept { return {vaddq_f64(a.v, b.v)}; }
inline DoublePair operator-(DoublePair a, DoublePair b) noexcept { return {vsubq_f64(a.v, b.v)}; }
inline DoublePair operator*(DoublePair a, DoublePair b) noexcept { return {vmulq_f64(a.v, b.v)}; }
inline DoublePair operator/(DoublePair a, DoublePair b) noexcept { return {vdivq_f64(a.v, b.v)}; }
inline DoublePair sqrt(DoublePair a) noexcept { return {vsqrtq_f64(a.v)}; }
inline DoublePair abs(DoublePair a) noexcept { return {vabsq_f64(a.v)}; }

// Lane masks: all bits set where true.
struct PairMask {
    uint64x2_t v;
};
inline PairMask operator<(DoublePair a, DoublePair b) noexcept { return {vcltq_f64(a.v, b.v)}; }
inline PairMask operator<=(DoublePair a, DoublePair b) noexcept { return {vcleq_f64(a.v, b.v)}; }
inline PairMask operator&(PairMask a, PairMask b) noexcept { return {vandq_u64(a.v, b.v)}; }
// Bit 0 = left lane, bit 1 = right lane.
inline int bitsOf(PairMask m) noexcept {
    const std::uint64_t lanes = vget_lane_u64(vreinterpret_u64_u32(vmovn_u64(m.v)), 0);
    return static_cast<int>((lanes & 1) | ((lanes >> 62) & 2));
}
// m ? a : b per lane.
inline DoublePair select(PairMask m, DoublePair a, DoublePair b) noexcept {
    return {vbslq_f64(m.v, a.v, b.v)};
}

#else

struct DoublePair {
    double l;
    double r;
};

inline DoublePair pairOf(double left, double right) noexcept { return {left, right}; }
inline DoublePair splat(double value) noexcept { return {value, value}; }
inline double leftOf(DoublePair a) noexcept { return a.l; }
inline double rightOf(DoublePair a) noexcept { return a.r; }

inline DoublePair operator+(DoublePair a, DoublePair b) noexcept { return {a.l + b.l, a.r + b.r}; }
inline DoublePair operator-(DoublePair a, DoublePair b) noexcept { return {a.l - b.l, a.r - b.r}; }
inline DoublePair operator*(DoublePair a, DoublePair b) noexcept { return {a.l * b.l, a.r * b.r}; }
inline DoublePair operator/(DoublePair a, DoublePair b) noexcept { return {a.l / b.l, a.r / b.r}; }
inline DoublePair sqrt(DoublePair a) noexcept { return {std::sqrt(a.l), std::sqrt(a.r)}; }
inline DoublePair abs(DoublePair a) noexcept { return {std::abs(a.l), std::abs(a.r)}; }

struct PairMask {
    bool l;
    bool r;
};
inline PairMask operator<(DoublePair a, DoublePair b) noexcept { return {a.l < b.l, a.r < b.r}; }
inline PairMask operator<=(DoublePair a, DoublePair b) noexcept { return {a.l <= b.l, a.r <= b.r}; }
inline PairMask operator&(PairMask a, PairMask b) noexcept { return {a.l && b.l, a.r && b.r}; }
inline int bitsOf(PairMask m) noexcept { return (m.l ? 1 : 0) | (m.r ? 2 : 0); }
inline DoublePair select(PairMask m, DoublePair a, DoublePair b) noexcept {
    return {m.l ? a.l : b.l, m.r ? a.r : b.r};
}

#endif

// std::max(a, b) exactly: a < b ? b : a.
inline DoublePair maxPair(DoublePair a, DoublePair b) noexcept { return select(a < b, b, a); }
// std::min(a, b) exactly: b < a ? b : a.
inline DoublePair minPair(DoublePair a, DoublePair b) noexcept { return select(b < a, b, a); }

// lolfireball: a + b * c and a - b * c, with one rounding where the processor can.
inline DoublePair addProduct(DoublePair a, DoublePair b, DoublePair c) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    return {vfmaq_f64(a.v, b.v, c.v)};
#else
    return a + b * c;
#endif
}
inline DoublePair subtractProduct(DoublePair a, DoublePair b, DoublePair c) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    return {vfmsq_f64(a.v, b.v, c.v)};
#else
    return a - b * c;
#endif
}

// lolfireball: two factors in one register. a + b * factors[Lane], and so on; Lane 0 is the left one.
template <int Lane> inline DoublePair scale(DoublePair b, DoublePair factors) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    return {vmulq_laneq_f64(b.v, factors.v, Lane)};
#else
    return b * splat(Lane == 0 ? leftOf(factors) : rightOf(factors));
#endif
}
template <int Lane>
inline DoublePair addScaled(DoublePair a, DoublePair b, DoublePair factors) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    return {vfmaq_laneq_f64(a.v, b.v, factors.v, Lane)};
#else
    return a + scale<Lane>(b, factors);
#endif
}
template <int Lane>
inline DoublePair subtractScaled(DoublePair a, DoublePair b, DoublePair factors) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    return {vfmsq_laneq_f64(a.v, b.v, factors.v, Lane)};
#else
    return a - scale<Lane>(b, factors);
#endif
}

// lolfireball: two doubles from memory, a pair's place in memory, and the left or the right lanes of
// two pairs side by side.
inline DoublePair loadPair(const double *from) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    return {vld1q_f64(from)};
#else
    return pairOf(from[0], from[1]);
#endif
}
inline const double *lanesOf(const DoublePair &a) noexcept {
    return reinterpret_cast<const double *>(&a);
}
inline DoublePair leftsOf(DoublePair a, DoublePair b) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    return {vzip1q_f64(a.v, b.v)};
#else
    return pairOf(leftOf(a), leftOf(b));
#endif
}
inline DoublePair rightsOf(DoublePair a, DoublePair b) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    return {vzip2q_f64(a.v, b.v)};
#else
    return pairOf(rightOf(a), rightOf(b));
#endif
}

} // namespace analog::math
