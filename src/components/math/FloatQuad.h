#pragma once

// lolfireball: four floats, one NEON register on 64-bit ARM, an array elsewhere. They are two stereo
// frames of the oversampled signal.

#include "components/math/DoublePair.h"

#include <array>
#include <cstddef>

namespace analog::math {

#if defined(ANALOG_DOUBLE_PAIR_NEON)

struct FloatQuad {
    float32x4_t v;
};

inline FloatQuad loadQuad(const float *from) noexcept { return {vld1q_f32(from)}; }
inline void storeQuad(float *to, FloatQuad a) noexcept { vst1q_f32(to, a.v); }
inline FloatQuad splatQuad(float value) noexcept { return {vdupq_n_f32(value)}; }
// {left, right, left, right}
inline FloatQuad repeatFrame(float left, float right) noexcept {
    const float32x2_t frame = vset_lane_f32(right, vdup_n_f32(left), 1);
    return {vcombine_f32(frame, frame)};
}
inline float firstOf(FloatQuad a) noexcept { return vgetq_lane_f32(a.v, 0); }
inline float secondOf(FloatQuad a) noexcept { return vgetq_lane_f32(a.v, 1); }
inline FloatQuad operator+(FloatQuad a, FloatQuad b) noexcept { return {vaddq_f32(a.v, b.v)}; }
inline FloatQuad operator-(FloatQuad a, FloatQuad b) noexcept { return {vsubq_f32(a.v, b.v)}; }
inline FloatQuad operator*(FloatQuad a, FloatQuad b) noexcept { return {vmulq_f32(a.v, b.v)}; }
// a + b * c and a - b * c with one rounding.
inline FloatQuad addProduct(FloatQuad a, FloatQuad b, FloatQuad c) noexcept {
    return {vfmaq_f32(a.v, b.v, c.v)};
}
inline FloatQuad subtractProduct(FloatQuad a, FloatQuad b, FloatQuad c) noexcept {
    return {vfmsq_f32(a.v, b.v, c.v)};
}
// {a0, b0, a1, b1} and {a2, b2, a3, b3}
inline FloatQuad zipLow(FloatQuad a, FloatQuad b) noexcept { return {vzip1q_f32(a.v, b.v)}; }
inline FloatQuad zipHigh(FloatQuad a, FloatQuad b) noexcept { return {vzip2q_f32(a.v, b.v)}; }
// {a0, a2, b0, b2} and {a1, a3, b1, b3}
inline FloatQuad evenOf(FloatQuad a, FloatQuad b) noexcept { return {vuzp1q_f32(a.v, b.v)}; }
inline FloatQuad oddOf(FloatQuad a, FloatQuad b) noexcept { return {vuzp2q_f32(a.v, b.v)}; }
// {a0, a1, b0, b1} and {a2, a3, b2, b3}
inline FloatQuad lowHalves(FloatQuad a, FloatQuad b) noexcept {
    return {vreinterpretq_f32_f64(
        vzip1q_f64(vreinterpretq_f64_f32(a.v), vreinterpretq_f64_f32(b.v)))};
}
inline FloatQuad highHalves(FloatQuad a, FloatQuad b) noexcept {
    return {vreinterpretq_f32_f64(
        vzip2q_f64(vreinterpretq_f64_f32(a.v), vreinterpretq_f64_f32(b.v)))};
}
inline DoublePair lowPair(FloatQuad a) noexcept { return {vcvt_f64_f32(vget_low_f32(a.v))}; }
inline DoublePair highPair(FloatQuad a) noexcept { return {vcvt_high_f64_f32(a.v)}; }
inline FloatQuad quadOf(DoublePair low, DoublePair high) noexcept {
    return {vcvt_high_f32_f64(vcvt_f32_f64(low.v), high.v)};
}

#else

struct FloatQuad {
    std::array<float, 4> v;
};

namespace detail {
template <class Lane> inline FloatQuad eachLane(Lane &&lane) noexcept {
    return {{lane(std::size_t{0}), lane(std::size_t{1}), lane(std::size_t{2}), lane(std::size_t{3})}};
}
} // namespace detail

inline FloatQuad loadQuad(const float *from) noexcept {
    return {{from[0], from[1], from[2], from[3]}};
}
inline void storeQuad(float *to, FloatQuad a) noexcept {
    for (std::size_t i = 0; i < 4; ++i)
        to[i] = a.v[i];
}
inline FloatQuad splatQuad(float value) noexcept { return {{value, value, value, value}}; }
inline FloatQuad repeatFrame(float left, float right) noexcept {
    return {{left, right, left, right}};
}
inline float firstOf(FloatQuad a) noexcept { return a.v[0]; }
inline float secondOf(FloatQuad a) noexcept { return a.v[1]; }
inline FloatQuad operator+(FloatQuad a, FloatQuad b) noexcept {
    return detail::eachLane([&](std::size_t i) { return a.v[i] + b.v[i]; });
}
inline FloatQuad operator-(FloatQuad a, FloatQuad b) noexcept {
    return detail::eachLane([&](std::size_t i) { return a.v[i] - b.v[i]; });
}
inline FloatQuad operator*(FloatQuad a, FloatQuad b) noexcept {
    return detail::eachLane([&](std::size_t i) { return a.v[i] * b.v[i]; });
}
inline FloatQuad addProduct(FloatQuad a, FloatQuad b, FloatQuad c) noexcept {
    return detail::eachLane([&](std::size_t i) { return a.v[i] + b.v[i] * c.v[i]; });
}
inline FloatQuad subtractProduct(FloatQuad a, FloatQuad b, FloatQuad c) noexcept {
    return detail::eachLane([&](std::size_t i) { return a.v[i] - b.v[i] * c.v[i]; });
}
inline FloatQuad zipLow(FloatQuad a, FloatQuad b) noexcept {
    return {{a.v[0], b.v[0], a.v[1], b.v[1]}};
}
inline FloatQuad zipHigh(FloatQuad a, FloatQuad b) noexcept {
    return {{a.v[2], b.v[2], a.v[3], b.v[3]}};
}
inline FloatQuad evenOf(FloatQuad a, FloatQuad b) noexcept {
    return {{a.v[0], a.v[2], b.v[0], b.v[2]}};
}
inline FloatQuad oddOf(FloatQuad a, FloatQuad b) noexcept {
    return {{a.v[1], a.v[3], b.v[1], b.v[3]}};
}
inline FloatQuad lowHalves(FloatQuad a, FloatQuad b) noexcept {
    return {{a.v[0], a.v[1], b.v[0], b.v[1]}};
}
inline FloatQuad highHalves(FloatQuad a, FloatQuad b) noexcept {
    return {{a.v[2], a.v[3], b.v[2], b.v[3]}};
}
inline DoublePair lowPair(FloatQuad a) noexcept { return pairOf(a.v[0], a.v[1]); }
inline DoublePair highPair(FloatQuad a) noexcept { return pairOf(a.v[2], a.v[3]); }
inline FloatQuad quadOf(DoublePair low, DoublePair high) noexcept {
    return {{static_cast<float>(leftOf(low)), static_cast<float>(rightOf(low)),
             static_cast<float>(leftOf(high)), static_cast<float>(rightOf(high))}};
}

#endif

} // namespace analog::math
