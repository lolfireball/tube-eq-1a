// SPDX-License-Identifier: AGPL-3.0-only
//
// Quick checks on a run of stereo samples. The idea and the limits are from ClouDSP's
// OversampledDevice (ASP 1976).
#pragma once

#include <algorithm>
#include <cmath>

#if defined(__aarch64__)
#include <arm_neon.h>
#endif

// Whether no sample is further from zero than the limit. False with a NaN.
inline bool allWithin(const float* left, const float* right, int count, float limit) noexcept
{
    int i = 0;
#if defined(__aarch64__)
    // Four compares side by side, so that none waits for the one before it.
    const float32x4_t limits = vdupq_n_f32(limit);
    uint32x4_t within[4] = {vdupq_n_u32(~0u), vdupq_n_u32(~0u), vdupq_n_u32(~0u), vdupq_n_u32(~0u)};
    for (; i + 8 <= count; i += 8)
    {
        within[0] = vandq_u32(within[0], vcaleq_f32(vld1q_f32(left + i), limits));
        within[1] = vandq_u32(within[1], vcaleq_f32(vld1q_f32(left + i + 4), limits));
        within[2] = vandq_u32(within[2], vcaleq_f32(vld1q_f32(right + i), limits));
        within[3] = vandq_u32(within[3], vcaleq_f32(vld1q_f32(right + i + 4), limits));
    }
    if (vminvq_u32(vandq_u32(vandq_u32(within[0], within[1]), vandq_u32(within[2], within[3]))) == 0) return false;
#endif
    for (; i < count; ++i)
        if (!(std::abs(left[i]) <= limit && std::abs(right[i]) <= limit)) return false;
    return true;
}

// Sound is told from silence by its first sample, nearly always.
inline bool isSilent(const float* left, const float* right, int count) noexcept
{
    return left[0] == 0.0f && right[0] == 0.0f && allWithin(left, right, count, 0.0f);
}

// The limit is far above any real audio (+600 dBFS) and far below what overflows the filters.
inline void zeroBrokenSamples(float* left, float* right, int count) noexcept
{
    constexpr float limit = 1.0e30f;
    if (allWithin(left, right, count, limit)) return;
    for (float* side : {left, right})
        std::replace_if(side, side + count, [](float x) { return !(std::abs(x) <= limit); }, 0.0f);   // NaN too
}
