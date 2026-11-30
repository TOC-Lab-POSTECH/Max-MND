#include "experiment.h"

#include "RCO.h"

#include <random>
#include <stdexcept>
#include <utility>

namespace mnd {
namespace {

using Clock = std::chrono::steady_clock;
using Wide = exact_alg::ExactInteger;

void validateParameters(const ExperimentParameters& p) {
    if (p.delta < 1 || p.n == 0 || p.n > static_cast<std::size_t>(p.delta)) {
        throw std::invalid_argument("Require 1 <= n <= delta on {1,...,delta} squared");
    }
    if (!(0.0 < p.epsilon && p.epsilon <= 1.0) ||
        !(0.0 < p.sample_failure_probability && p.sample_failure_probability < 1.0)) {
        throw std::invalid_argument("Require 0 < epsilon <= 1 and 0 < sample failure probability < 1");
    }
}

std::chrono::nanoseconds elapsed(Clock::time_point start, Clock::time_point end) {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(end - start);
}

ScoreComparison compare(Wide numerator, Wide denominator, Wide exact_numerator,
                        Wide exact_denominator, std::size_t n) {
    // Avoid cross-products when comparing scores on the same area scale.
    const bool same_denominator = denominator == exact_denominator;
    const Wide gap_numerator = same_denominator
        ? exact_numerator - numerator
        : exact_numerator * denominator - numerator * exact_denominator;
    const Wide gap_denominator = same_denominator ? denominator : exact_denominator * denominator;
    const long double gap = static_cast<long double>(gap_numerator) /
                            static_cast<long double>(gap_denominator);
    return {static_cast<long double>(numerator) / static_cast<long double>(denominator),
            gap, gap / n};
}

RcoMeasurement measureRco(const std::vector<Point>& points, const ExperimentParameters& parameters,
                          Wide exact_numerator, Wide delta_squared) {
    const auto rco_start = Clock::now();
    const RangeTree oracle(points);
    const auto rco_end = Clock::now();
    const CompressedXTree tree(oracle, static_cast<int>(parameters.n),
                               parameters.delta, parameters.epsilon);
    const auto compression_end = Clock::now();
    const auto approx = tree.find_best_grid_rectangle();
    const auto search_end = Clock::now();

    std::size_t point_count = 0;
    const auto bounds = approx.integer_bounds();
    if (!bounds.empty()) {
        for (const Point& p : points) {
            point_count += bounds.x_min <= p.x && p.x <= bounds.x_max &&
                           bounds.y_min <= p.y && p.y <= bounds.y_max;
        }
    }
    const Wide approx_denominator = approx.area_denominator();
    const Wide signed_score = Wide(point_count) * approx_denominator -
                              Wide(parameters.n) * approx.area_numerator();
    const Wide approx_numerator = signed_score >= 0 ? signed_score : -signed_score;
    const auto evaluation_end = Clock::now();
    // CompressedXTree requires n*M^2 to fit int64, so the largest cross-product
    // here, n*M^2*delta^2, fits the signed exact integer type.
    const auto rco_score = compare(approx_numerator, approx_denominator,
                                   exact_numerator, delta_squared, parameters.n);
    return {approx, point_count, rco_score, elapsed(rco_start, rco_end),
            elapsed(rco_end, compression_end), elapsed(compression_end, search_end),
            elapsed(search_end, evaluation_end)};
}

} // namespace

ExperimentResult run_experiment(const ExperimentParameters& parameters) {
    validateParameters(parameters);
    const auto points = exact_alg::generate_unique_grid_points(
        parameters.n, parameters.delta, parameters.point_seed);
    return run_experiment(points, parameters);
}

ExperimentResult run_experiment(const std::vector<Point>& points,
                                const ExperimentParameters& parameters) {
    validateParameters(parameters);
    if (points.size() != parameters.n) {
        throw std::invalid_argument("parameters.n must equal points.size()");
    }
    for (const Point& p : points) {
        if (p.x < 1 || p.x > parameters.delta || p.y < 1 || p.y > parameters.delta) {
            throw std::invalid_argument("point outside {1,...,delta} squared");
        }
    }

    // The exact entry point also validates unit weights and distinct x and y.
    const auto exact_start = Clock::now();
    auto exact = exact_alg::maximum_numerical_discrepancy(points, parameters.delta);
    const auto exact_end = Clock::now();
    const Wide delta_squared = Wide(parameters.delta) * parameters.delta;
    const Wide exact_numerator = exact.maximum().numerator;
    const long double exact_discrepancy = static_cast<long double>(exact_numerator) /
                                          static_cast<long double>(delta_squared);

    const auto rco = measureRco(points, parameters, exact_numerator, delta_squared);
    std::mt19937_64 rng(parameters.sample_seed);
    auto sampling = grid_mnd::approximate(points, parameters.delta, parameters.epsilon,
                                          parameters.sample_failure_probability, rng);
    const auto sampling_score = compare(sampling.discrepancy_numerator, delta_squared,
                                        exact_numerator, delta_squared, parameters.n);

    return {
        parameters,
        {std::move(exact), exact_discrepancy, elapsed(exact_start, exact_end)},
        rco,
        {std::move(sampling), sampling_score}
    };
}

} // namespace mnd
