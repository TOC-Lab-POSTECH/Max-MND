#ifndef MND_EXPERIMENT_H
#define MND_EXPERIMENT_H

#include "approx_alg.h"
#include "exact_alg.h"
#include "sampling.h"

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace mnd {

struct ExperimentParameters {
    std::size_t n;
    int delta;
    double epsilon;
    double sample_failure_probability = 0.1;
    std::uint64_t point_seed = 0;
    std::uint64_t sample_seed = 1;
};

// Scores use the original point set. Gaps are measured against the exact value
// and are NaN when no exact baseline was computed.
struct ScoreComparison {
    long double discrepancy;   // |count - n * area_fraction|
    long double additive_gap;   // exact discrepancy minus this discrepancy
    long double normalized_gap; // additive_gap / n
};

struct ExactMeasurement {
    exact_alg::Result result;
    long double discrepancy;  // Point-count units.
    std::chrono::nanoseconds elapsed;
};

struct RcoMeasurement {
    ApproxResult result;  // Also contains the algorithm's oracle_queries.
    std::size_t point_count;
    ScoreComparison score;
    std::chrono::nanoseconds oracle_build_time;
    std::chrono::nanoseconds compression_time;
    std::chrono::nanoseconds search_time;
    std::chrono::nanoseconds evaluation_time; // Full-input recount, no oracle call.
};

struct SamplingMeasurement {
    grid_mnd::Result result; // Includes search time and full-input evaluation time.
    ScoreComparison score;
};

struct ExperimentResult {
    ExperimentParameters parameters;
    ExactMeasurement exact;
    RcoMeasurement rco;
    SamplingMeasurement sampling;
};

struct ApproxExperimentResult {
    RcoMeasurement rco;
    SamplingMeasurement sampling;
};

struct AlgorithmSelection {
    bool exact = true;
    bool rco = true;
    bool sampling = true;
};

struct SelectedExperimentResult {
    ExperimentParameters parameters;
    std::optional<ExactMeasurement> exact;
    std::optional<RcoMeasurement> rco;
    std::optional<SamplingMeasurement> sampling;
};

// Owns one input set and reuses its exact measurement across epsilon values.
// The input conditions are the same as for run_experiment. run() supplies epsilon.
class ExperimentTrial {
public:
    ExperimentTrial(std::vector<Point> points, const ExperimentParameters& parameters,
                    AlgorithmSelection algorithms = {});
    SelectedExperimentResult run(double epsilon);

private:
    std::vector<Point> points_;
    ExperimentParameters parameters_;
    AlgorithmSelection algorithms_;
    std::optional<ExactMeasurement> exact_;
};

// The generated input has distinct x and y in {1,...,delta}, with unit weights.
// Requires 1 <= n <= delta, 0 < epsilon <= 1, and 0 < sample_failure_probability < 1.
ExperimentResult run_experiment(const ExperimentParameters& parameters);

// The caller supplies the same input to all three algorithms. Its size must equal
// parameters.n, and the same coordinate and weight conditions apply.
// Coordinates are in [1,delta]; the continuous area domain is [0,delta]^2.
ExperimentResult run_experiment(const std::vector<Point>& points,
                                const ExperimentParameters& parameters);

// Uses the same input conditions as run_experiment, and runs only RCO and sampling.
ApproxExperimentResult run_approx_experiment(const std::vector<Point>& points,
                                            const ExperimentParameters& parameters);

} // namespace mnd

#endif
