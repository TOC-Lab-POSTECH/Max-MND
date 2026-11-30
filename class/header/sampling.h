#ifndef GRID_MND_H
#define GRID_MND_H

#include "exact_alg.h"
#include "point.h"

#include <chrono>
#include <cstddef>
#include <random>
#include <vector>

namespace grid_mnd {

// Coordinates of the geometric rectangle, with an inclusion flag for each edge.
// A singleton interval has equal coordinates and includes both endpoints.
struct GridRectangle {
    int left = 0, right = 0, bottom = 0, top = 0;
    bool left_closed = true, right_closed = true;
    bool bottom_closed = true, top_closed = true;

    bool contains(const Point& point) const noexcept;
};

struct Result {
    GridRectangle rectangle;
    std::size_t x_atoms = 0, y_atoms = 0;
    std::size_t sample_size = 0, sample_count = 0, point_count = 0;
    // Both results use point-count scale: |C - n * area / delta^2|.
    long double estimated_discrepancy = 0, discrepancy = 0; //estimate: 추정 discrepancy, discrepancy: 실제 discrepancy
    exact_alg::ExactInteger discrepancy_numerator{};  // Exact true score times delta^2.
    // Search includes validation, sampling, grid construction, and enumeration.
    std::chrono::nanoseconds search_time{}, evaluation_time{};
};

// Input: distinct integer x and y coordinates in [0, delta], unit weights.
// With probability >= 1 - failure_probability, the true discrepancy of the
// returned rectangle is within epsilon * n of the continuous rectangle optimum.
// The search uses a uniform sample and its axis quantile grid. Runs in
// O(n + s log(s + 1) + x_atoms^2 * y_atoms^2) time for sample size s.
// delta > 0, 0 < epsilon <= 1, and 0 < failure_probability < 1.
// Invalid scalar parameters, coordinates, or weights raise invalid_argument.
// Empty input returns zero counts and scores with the origin rectangle.
Result approximate(const std::vector<Point>& points, int delta, double epsilon,
                   double failure_probability, std::mt19937_64& rng);

} // namespace grid_mnd

#endif
