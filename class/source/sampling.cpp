#include "sampling.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <limits>
#include <stdexcept>

namespace grid_mnd {
namespace {

using Count = std::uint32_t;
using Wide = exact_alg::ExactInteger;
using Clock = std::chrono::steady_clock;

std::size_t sample_size(std::size_t n, long double epsilon, long double failure) {
    // For A <= n, partition each sorted axis into blocks of floor(n/A)
    // points, with a possibly smaller last block. There are at most 2A
    // blocks per axis. Every rectangle is bracketed by rectangles on the
    // block cut ranks, whose mass difference is at most 4/A <= epsilon/8.
    // Hoeffding for sampling without replacement and a union bound over
    // at most (2A+2)^4 cut-aligned rectangles give another epsilon/8 of uniform error.
    const long double blocks = std::ceil(32.0L / epsilon);
    if (blocks > n) {
        return n;
    }
    const long double log_factor = std::log(2.0L) - std::log(failure)
                                 + 4.0L * std::log(2.0L * blocks + 2.0L);
    const long double required = std::ceil(32.0L * log_factor / (epsilon * epsilon));
    return required >= n ? n : static_cast<std::size_t>(required);
}

struct AxisGrid {
    std::vector<int> cuts;

    std::size_t atom_count() const { return 2 * cuts.size() - 1; }
    int low(std::size_t atom) const { return cuts[atom / 2]; }
    int high(std::size_t atom) const { return cuts[(atom + 1) / 2]; }

    std::size_t atom_of(int coordinate) const {
        const auto cut = std::lower_bound(cuts.begin(), cuts.end(), coordinate);
        const auto index = static_cast<std::size_t>(cut - cuts.begin());
        // The endpoint delta is a cut, so cut is always dereferenceable.
        return *cut == coordinate ? 2 * index : 2 * index - 1;
    }
};

AxisGrid make_axis_grid(const std::vector<Point>& sample, int Point::* axis,
                        int delta, std::size_t stride) {
    std::vector<int> coordinates;
    coordinates.reserve(sample.size());
    for (const Point& point : sample) {
        coordinates.push_back(point.*axis);
    }
    std::sort(coordinates.begin(), coordinates.end());

    AxisGrid result;
    result.cuts.push_back(0);
    // Every stride-th rank is marked. A gap between marked coordinates
    // contains fewer than stride sample points, including the end gaps.
    for (std::size_t i = stride - 1; i < coordinates.size(); i += stride) {
        if (result.cuts.back() != coordinates[i]) {
            result.cuts.push_back(coordinates[i]);
        }
    }
    if (result.cuts.back() != delta) {
        result.cuts.push_back(delta);
    }
    if (result.cuts.size() > std::numeric_limits<std::size_t>::max() / 2) {
        throw std::length_error("Quantile grid axis is too large.");
    }
    return result;
}

GridRectangle make_rectangle(const AxisGrid& x, const AxisGrid& y,
                             std::size_t left, std::size_t right,
                             std::size_t bottom, std::size_t top) {
    return {x.low(left), x.high(right), y.low(bottom), y.high(top),
            left % 2 == 0, right % 2 == 0, bottom % 2 == 0, top % 2 == 0};
}

Wide score_numerator(Count inside, Count total, std::uint64_t area,
                     std::uint64_t domain_area) {
    const Wide signed_score = Wide(inside) * domain_area - Wide(total) * area;
    return signed_score < 0 ? -signed_score : signed_score;
}

Result search(const std::vector<Point>& points, int delta, std::uint64_t domain_area,
              double epsilon, double failure_probability, std::mt19937_64& rng) {
    Result result;
    if (points.empty()) {
        return result;
    }

    const std::size_t s = sample_size(points.size(), epsilon, failure_probability);
    result.sample_size = s;
    std::vector<Point> sample;
    const std::vector<Point>* selected = &points;
    if (s < points.size()) {
        sample.reserve(s);
        std::sample(points.begin(), points.end(), std::back_inserter(sample), s, rng);
        selected = &sample;
    }

    // Marking stride-th ranks bounds the sample mass of every open gap by
    // (stride-1)/s < epsilon/8. The cuts themselves are singleton atoms.
    const auto stride = static_cast<std::size_t>(
        std::max(1.0L, std::ceil(static_cast<long double>(epsilon) * s / 8)));
    const AxisGrid x = make_axis_grid(*selected, &Point::x, delta, stride);
    const AxisGrid y = make_axis_grid(*selected, &Point::y, delta, stride);
    result.x_atoms = x.atom_count();
    result.y_atoms = y.atom_count();
    const std::size_t pitch = result.x_atoms + 1;
    const std::size_t rows = result.y_atoms + 1;
    std::vector<Count> prefix;
    if (rows > prefix.max_size() / pitch) {
        throw std::length_error("Quantile grid prefix table is too large.");
    }
    prefix.resize(rows * pitch, 0);

    for (const Point& point : *selected) {
        const std::size_t row = y.atom_of(point.y) + 1;
        const std::size_t column = x.atom_of(point.x) + 1;
        ++prefix[row * pitch + column];
    }
    for (std::size_t row = 1; row < rows; ++row) {
        Count row_sum = 0;
        for (std::size_t column = 1; column < pitch; ++column) {
            const std::size_t index = row * pitch + column;
            row_sum += prefix[index];
            prefix[index] = row_sum + prefix[index - pitch];
        }
    }

    // A rectangle snaps inward when sample density dominates its area and
    // outward otherwise. In either case area changes favorably. At most four
    // gaps are partially crossed, costing at most epsilon/2 of sample mass.
    // If the inward rectangle is empty, the original positive score is already
    // at most epsilon/2, so any candidate with nonnegative score suffices.
    // The uniform sample error of epsilon/4 enters both before and after search.
    Wide best{};
    for (std::size_t bottom = 0; bottom < result.y_atoms; ++bottom) {
        const Count* below = &prefix[bottom * pitch];
        for (std::size_t top = bottom; top < result.y_atoms; ++top) {
            const Count* through_top = &prefix[(top + 1) * pitch];
            const auto height = static_cast<std::uint64_t>(y.high(top) - y.low(bottom));
            for (std::size_t left = 0; left < result.x_atoms; ++left) {
                const Count before_left = through_top[left] - below[left];
                const int lower_x = x.low(left);
                for (std::size_t right = left; right < result.x_atoms; ++right) {
                    const Count inside = through_top[right + 1] - below[right + 1] - before_left;
                    const auto area = height * static_cast<std::uint64_t>(x.high(right) - lower_x);
                    const Wide score = score_numerator(inside, static_cast<Count>(s), area, domain_area);
                    if (score > best) {
                        best = score;
                        result.rectangle = make_rectangle(x, y, left, right, bottom, top);
                        result.sample_count = inside;
                    }
                }
            }
        }
    }
    result.estimated_discrepancy = static_cast<long double>(best) / domain_area
                                 * (static_cast<long double>(points.size()) / s);
    return result;
}

} // namespace

bool GridRectangle::contains(const Point& point) const noexcept {
    return (point.x > left || (left_closed && point.x == left))
        && (point.x < right || (right_closed && point.x == right))
        && (point.y > bottom || (bottom_closed && point.y == bottom))
        && (point.y < top || (top_closed && point.y == top));
}

Result approximate(const std::vector<Point>& points, int delta, double epsilon,
                   double failure_probability, std::mt19937_64& rng) {
    const auto search_start = Clock::now();
    if (delta <= 0 || !(epsilon > 0 && epsilon <= 1)
        || !(failure_probability > 0 && failure_probability < 1)) {
        throw std::invalid_argument("Require delta > 0, 0 < epsilon <= 1 and 0 < failure_probability < 1.");
    }
    if (points.size() > static_cast<std::uint64_t>(delta) + 1) {
        throw std::invalid_argument("Too many points for distinct integer coordinates on each axis.");
    }
    for (const Point& point : points) {
        if (point.x < 0 || point.x > delta || point.y < 0 || point.y > delta || point.w != 1.0) {
            throw std::invalid_argument("Each point must lie in [0, delta]^2 and have weight 1.");
        }
    }

    const auto side = static_cast<std::uint64_t>(delta);
    const auto domain_area = side * side;
    Result result = search(points, delta, domain_area, epsilon, failure_probability, rng);
    const auto evaluation_start = Clock::now();
    result.search_time = std::chrono::duration_cast<std::chrono::nanoseconds>(evaluation_start - search_start);

    const auto& rectangle = result.rectangle;
    for (const Point& point : points) {
        if (rectangle.contains(point)) {
            ++result.point_count;
        }
    }
    const auto area = static_cast<std::uint64_t>(rectangle.right - rectangle.left)
                    * static_cast<std::uint64_t>(rectangle.top - rectangle.bottom);
    result.discrepancy_numerator = score_numerator(static_cast<Count>(result.point_count),
                                                  static_cast<Count>(points.size()), area, domain_area);
    result.discrepancy = static_cast<long double>(result.discrepancy_numerator) / domain_area;
    result.evaluation_time = std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - evaluation_start);
    return result;
}

} // namespace grid_mnd
