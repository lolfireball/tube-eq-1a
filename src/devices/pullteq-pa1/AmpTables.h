#pragma once

#include "components/math/DoublePair.h"

#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>

// lolfireball: starting values for the two equations of the amplifier (TubeFeedbackAmp.h), so that
// one exact step ends within the solver's tolerance. A table is a list of rows of equal width over
// -range to +range. A row holds pairs of doubles: first the terms of a parabola, start + rise x +
// bend x^2, for two values at once, then what is the same all over the row. So both values of a
// channel come out of one register.
namespace analog::pullteq_pa1 {

// The rows of the left and the right channel, in bytes from the row at 0.
struct RowOffsets {
    std::size_t left, right;
};

// Collects how far places are from 0, see StartTable::isWithin().
using TableReach = std::uint64_t;

template <std::size_t PairsPerRow, int RangeBits, int RowsPerUnitBits> class StartTable {
  public:
    using Row = std::array<std::array<double, 2>, PairsPerRow>;
    static constexpr int rangeBits = RangeBits; // range = 2^rangeBits

    // rowOver(from, to) = the row for the places in between.
    template <class RowOver> void build(RowOver &&rowOver) noexcept {
        constexpr double width = 1.0 / (1 << RowsPerUnitBits);
        for (std::size_t i = 0; i < rowCount; ++i) {
            const auto row = static_cast<double>(i) - (i < rowCount / 2 ? 0 : rowCount);
            rows_[i] = rowOver(width * row, width * (row + 1.0));
        }
    }

    // Pair number p of the row at 0.
    [[nodiscard]] const double *pair(std::size_t p) const noexcept { return rows_[0][p].data(); }

    // place: left, right. One outside the table (or NaN) gets some row inside it, a wrong one.
    [[gnu::always_inline]] static RowOffsets rowsAt(const double *place,
                                                    TableReach &reach) noexcept {
        return {rowAt(place[0], reach), rowAt(place[1], reach)};
    }
    // Whether all places collected were within +-2^Bits.
    template <int Bits>
    [[nodiscard]] static constexpr bool isWithin(TableReach reach) noexcept {
        static_assert(Bits <= RangeBits);
        return reach < std::uint64_t{1} << (Bits + fractionBits);
    }

  private:
    // The negative places come after the positive ones: as a row's number wraps around.
    static constexpr std::size_t rowCount = std::size_t{2} << (RangeBits + RowsPerUnitBits);
    // Places become fixed-point numbers, with so many bits for the part of a row that these bits,
    // set to 0, make the row's number its place in memory (but for a factor of 1 or 3).
    static constexpr int partBits = std::countr_zero(sizeof(Row));
    static constexpr int fractionBits = RowsPerUnitBits + partBits;

    [[gnu::always_inline]] static std::size_t rowAt(double place, TableReach &reach) noexcept {
        const std::int64_t fixed = fixedPoint(place * (1 << fractionBits));
        reach |= static_cast<std::uint64_t>(fixed ^ (fixed >> 63));
        constexpr std::uint64_t rowMask = (std::uint64_t{rowCount} - 1) << partBits;
        return static_cast<std::size_t>(static_cast<std::uint64_t>(fixed) & rowMask) *
               (sizeof(Row) >> partBits);
    }
    [[gnu::always_inline]] static std::int64_t fixedPoint(double x) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
        return vcvtd_s64_f64(x); // one instruction with the factor before it; saturates, NaN is 0
#else
        constexpr double most = 1.0e18;
        return static_cast<std::int64_t>(x > most ? most : x > -most ? x : -most); // NaN is -most
#endif
    }

    alignas(64) std::array<Row, rowCount> rows_;
};

// A pair of a row; first: that pair in the row at 0.
[[gnu::always_inline]] inline analog::math::DoublePair pairAt(const double *first,
                                                              std::size_t row) noexcept {
    return analog::math::loadPair(
        reinterpret_cast<const double *>(reinterpret_cast<const std::byte *>(first) + row));
}

} // namespace analog::pullteq_pa1
