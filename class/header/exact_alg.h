#ifndef EXACT_ALG_H
#define EXACT_ALG_H

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "point.h"

#if !defined(__SIZEOF_INT128__)
#include <type_traits>
#endif

namespace exact_alg {

// For 32-bit Point coordinates, even the largest intermediate fits in 128 bits.
#if defined(__SIZEOF_INT128__)
using ExactInteger = __int128_t;
#else
// Signed two's-complement arithmetic with four little-endian base-2^32 limbs.
// Only unsigned operations are used internally. Algorithm scores and bridge
// products are strictly inside the signed 128-bit range for 32-bit coordinates.
class ExactInteger {//integer 범위를 넘어가는 계산을 처리하기 위해 필요한 class
    using Word = std::uint32_t;
    using DoubleWord = std::uint64_t;
    Word words_[4]{};

    constexpr bool negative() const { return (words_[3] >> 31) != 0; }

    // Unsigned division by ten for printing the magnitude (including 2^127).
    unsigned takeDecimalDigit() {
        DoubleWord remainder = 0;
        for (int j = 3; j >= 0; --j) {
            const DoubleWord part = (remainder << 32) | words_[j];
            words_[j] = static_cast<Word>(part / 10);
            remainder = part % 10;
        }
        return static_cast<unsigned>(remainder);
    }

public:
    constexpr ExactInteger() = default;

    template<class T, std::enable_if_t<std::is_integral_v<T> && sizeof(T) <= 8, int> = 0>
    constexpr ExactInteger(T value) {
        const DoubleWord low = static_cast<DoubleWord>(value);
        words_[0] = static_cast<Word>(low);
        words_[1] = static_cast<Word>(low >> 32);
        if constexpr (std::is_signed_v<T>) {
            if (value < 0) words_[2] = words_[3] = UINT32_MAX;
        }
    }

    friend constexpr bool operator==(const ExactInteger& a, const ExactInteger& b) {
        for (int j = 0; j < 4; ++j)
            if (a.words_[j] != b.words_[j]) return false;
        return true;
    }
    friend constexpr bool operator!=(const ExactInteger& a, const ExactInteger& b) { return !(a == b); }

    friend constexpr bool operator<(const ExactInteger& a, const ExactInteger& b) {
        if (a.negative() != b.negative()) return a.negative();
        for (int j = 3; j >= 0; --j)
            if (a.words_[j] != b.words_[j]) return a.words_[j] < b.words_[j];
        return false;
    }
    friend constexpr bool operator>(const ExactInteger& a, const ExactInteger& b) { return b < a; }
    friend constexpr bool operator<=(const ExactInteger& a, const ExactInteger& b) { return !(b < a); }
    friend constexpr bool operator>=(const ExactInteger& a, const ExactInteger& b) { return !(a < b); }

    friend constexpr ExactInteger operator+(const ExactInteger& a, const ExactInteger& b) {
        ExactInteger result;
        DoubleWord carry = 0;
        for (int j = 0; j < 4; ++j) {
            const DoubleWord sum = DoubleWord(a.words_[j]) + b.words_[j] + carry;
            result.words_[j] = static_cast<Word>(sum);
            carry = sum >> 32;
        }
        return result;
    }
    friend constexpr ExactInteger operator-(ExactInteger x) {
        for (auto& word : x.words_) word = ~word;
        return x + 1;
    }
    friend constexpr ExactInteger operator-(const ExactInteger& a, const ExactInteger& b) {
        return a + (-b);
    }

    friend constexpr ExactInteger operator*(const ExactInteger& a, const ExactInteger& b) {
        ExactInteger result;
        for (int i = 0; i < 4; ++i) {
            DoubleWord carry = 0;
            for (int j = 0; i + j < 4; ++j) {
                const DoubleWord sum = DoubleWord(a.words_[i]) * b.words_[j]
                                     + result.words_[i + j] + carry;
                result.words_[i + j] = static_cast<Word>(sum);
                carry = sum >> 32;
            }
        }
        return result;
    }

    explicit operator long double() const {
        const ExactInteger magnitude = negative() ? -*this : *this;
        long double value = 0;
        for (int j = 3; j >= 0; --j)
            value = value * 4294967296.0L + magnitude.words_[j];
        return negative() ? -value : value;
    }

    std::string decimal() const {
        ExactInteger magnitude = negative() ? -*this : *this;
        std::string digits;
        do {
            digits.push_back(static_cast<char>('0' + magnitude.takeDecimalDigit()));
        } while (magnitude != 0);
        if (negative()) digits.push_back('-');
        return std::string(digits.rbegin(), digits.rend());
    }
};
#endif

enum class Boundary { closed, open };

struct Rectangle {
    int x_min, y_min, x_max, y_max;
};

struct Optimum {
    Rectangle rectangle;
    Boundary boundary;
    std::size_t count;       // Counts endpoints iff boundary == Boundary::closed.
    ExactInteger numerator;  // Divide by Result::denominator for the discrepancy.
};

struct Result {
    Optimum d_o;  // max(closed count / n - area / delta^2).
    Optimum d_l;  // max(area / delta^2 - open interior count / n).
    ExactInteger denominator;  // n * delta^2 for both numerators.

    Optimum maximum() const;  // Ties between signs favor d_o.
    long double normalized(const Optimum& optimum) const;
};

// Continuous axis-aligned rectangles inside [0,delta]^2, integer input points.
// Requires delta > 0, n >= 1, unit weights, unique x, and unique y.
// A dense witness may have zero area. The sparse witness is an open rectangle
// (a supremum witness if a caller only allows closed rectangles).
// Throws std::invalid_argument on invalid input. Does not modify points.
Result maximum_numerical_discrepancy(const std::vector<Point>& points, int delta);

// Sample each axis without replacement from {0,...,delta}, then randomly pair.
// n may be zero but cannot exceed delta+1. Both endpoints can be sampled.
std::vector<Point> generate_unique_points(std::size_t n, int delta, std::uint64_t seed);

// Sample from {1,...,delta} on both axes for a shared RCO/MND input.
// Requires delta > 0 and n <= delta.
std::vector<Point> generate_unique_grid_points(std::size_t n, int delta, std::uint64_t seed);

// Exact decimal representation, including on compilers without a stream operator
// for native 128-bit integers.
std::string to_decimal(ExactInteger value);

}  // namespace exact_alg

#endif
