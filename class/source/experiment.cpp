#include "experiment.h"

#include "RCO.h"

#include <limits>
#include <random>
#include <stdexcept>
#include <utility>

namespace mnd {
namespace {

using Clock = std::chrono::steady_clock;
using Wide = exact_alg::ExactInteger;

struct ExactBaseline {
    Wide numerator;
    Wide denominator;
};

void validateParameters(const ExperimentParameters& p) {
    if (p.delta < 1 || p.n == 0 || p.n > static_cast<std::size_t>(p.delta)) {
        throw std::invalid_argument("Require 1 <= n <= delta on {1,...,delta} squared");
    }
    if (!(0.0 < p.sample_failure_probability && p.sample_failure_probability < 1.0)) {
        throw std::invalid_argument("Require 0 < sample failure probability < 1");
    }
}

void validateEpsilon(double epsilon) {
    if (!(0.0 < epsilon && epsilon <= 1.0)) {
        throw std::invalid_argument("Require 0 < epsilon <= 1");
    }
}

void validateInput(const std::vector<Point>& points, const ExperimentParameters& p) {
    validateParameters(p);
    if (points.size() != p.n) {
        throw std::invalid_argument("parameters.n must equal points.size()");
    }
    for (const Point& point : points) {
        if (point.x < 1 || point.x > p.delta || point.y < 1 || point.y > p.delta) {
            throw std::invalid_argument("point outside {1,...,delta} squared");
        }
        if (point.w != 1.0) {
            throw std::invalid_argument("Each point must have unit weight");
        }
    }
}

std::chrono::nanoseconds elapsed(Clock::time_point start, Clock::time_point end) {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(end - start);
}

ExactMeasurement measureExact(const std::vector<Point>& points, int delta) {
    const auto start = Clock::now();
    auto result = exact_alg::maximum_numerical_discrepancy(points, delta);
    const auto end = Clock::now();
    const Wide delta_squared = Wide(delta) * delta;
    const auto discrepancy = static_cast<long double>(result.maximum().numerator) /
                             static_cast<long double>(delta_squared);
    return {std::move(result), discrepancy, elapsed(start, end)};
}

ScoreComparison compare(Wide numerator, Wide denominator, const ExactBaseline* exact,
                        std::size_t n) {
    const auto discrepancy = static_cast<long double>(numerator) /
                             static_cast<long double>(denominator);
    if (!exact) {
        const auto absent = std::numeric_limits<long double>::quiet_NaN();
        return {discrepancy, absent, absent};
    }
    // Avoid cross-products when comparing scores on the same area scale.
    const bool same_denominator = denominator == exact->denominator;
    const Wide gap_numerator = same_denominator
        ? exact->numerator - numerator
        : exact->numerator * denominator - numerator * exact->denominator;
    const Wide gap_denominator = same_denominator ? denominator : exact->denominator * denominator;
    const long double gap = static_cast<long double>(gap_numerator) /
                            static_cast<long double>(gap_denominator);
    return {discrepancy, gap, gap / n};
}

RcoMeasurement measureRco(const std::vector<Point>& points, const ExperimentParameters& parameters,
                          const ExactBaseline* exact) {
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
    const auto rco_score = compare(approx_numerator, approx_denominator, exact, parameters.n);
    return {approx, point_count, rco_score, elapsed(rco_start, rco_end),
            elapsed(rco_end, compression_end), elapsed(compression_end, search_end),
            elapsed(search_end, evaluation_end)};
}

SamplingMeasurement measureSampling(const std::vector<Point>& points,
                                    const ExperimentParameters& parameters,
                                    const ExactBaseline* exact) {
    std::mt19937_64 rng(parameters.sample_seed);
    auto sampling = grid_mnd::approximate(points, parameters.delta, parameters.epsilon,
                                          parameters.sample_failure_probability, rng);
    const Wide delta_squared = Wide(parameters.delta) * parameters.delta;
    const auto sampling_score = compare(sampling.discrepancy_numerator, delta_squared,
                                       exact, parameters.n);
    return {std::move(sampling), sampling_score};
}

SelectedExperimentResult measureSelected(const std::vector<Point>& points,
                                         const ExperimentParameters& parameters,
                                         AlgorithmSelection algorithms,
                                         std::optional<ExactMeasurement>& exact) {
    validateEpsilon(parameters.epsilon);
    SelectedExperimentResult result{parameters, std::nullopt, std::nullopt, std::nullopt};
    std::optional<ExactBaseline> baseline;
    if (algorithms.exact) {
        if (!exact) {
            exact = measureExact(points, parameters.delta);
        }
        result.exact = exact;
        baseline = ExactBaseline{exact->result.maximum().numerator,
                                 Wide(parameters.delta) * parameters.delta};
    }
    const auto* exact_baseline = baseline ? &*baseline : nullptr;
    if (algorithms.rco) {
        result.rco = measureRco(points, parameters, exact_baseline);
    }
    if (algorithms.sampling) {
        result.sampling = measureSampling(points, parameters, exact_baseline);
    }
    return result;
}

} // namespace

ExperimentTrial::ExperimentTrial(std::vector<Point> points, const ExperimentParameters& parameters,
                                 AlgorithmSelection algorithms)
    : points_(std::move(points)), parameters_(parameters), algorithms_(algorithms) {
    validateInput(points_, parameters_);
    if (!(algorithms_.exact || algorithms_.rco || algorithms_.sampling)) {
        throw std::invalid_argument("Select at least one algorithm");
    }
}

SelectedExperimentResult ExperimentTrial::run(double epsilon) {
    parameters_.epsilon = epsilon;
    return measureSelected(points_, parameters_, algorithms_, exact_);
}

ExperimentResult run_experiment(const ExperimentParameters& parameters) {
    validateParameters(parameters);
    validateEpsilon(parameters.epsilon);
    const auto points = exact_alg::generate_unique_grid_points(
        parameters.n, parameters.delta, parameters.point_seed);
    return run_experiment(points, parameters);
}

ExperimentResult run_experiment(const std::vector<Point>& points,
                                const ExperimentParameters& parameters) {
    validateInput(points, parameters);
    std::optional<ExactMeasurement> exact;
    auto result = measureSelected(points, parameters, {}, exact);
    return {parameters, std::move(*result.exact), std::move(*result.rco),
            std::move(*result.sampling)};
}

ApproxExperimentResult run_approx_experiment(const std::vector<Point>& points,
                                            const ExperimentParameters& parameters) {
    validateInput(points, parameters);
    std::optional<ExactMeasurement> exact;
    auto result = measureSelected(points, parameters, {false, true, true}, exact);
    return {std::move(*result.rco), std::move(*result.sampling)};
}

} // namespace mnd
