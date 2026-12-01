#include "experiment.h"

#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {

struct Options {
    mnd::ExperimentParameters parameters{};
    std::vector<double> epsilons;
    std::uint64_t trials = 1;
    mnd::AlgorithmSelection algorithms{};
};

void print_usage(std::ostream& out) {
    out << "Usage: mnd_bench [--algorithms LIST | --approx-only] n delta epsilon[,epsilon...] "
           "[trials] [point_seed] [sample_seed] [failure_probability]\n"
           "Requires 1 <= n <= delta, 0 < epsilon <= 1, and trials >= 1.\n"
           "Defaults: trials=1, point_seed=0, sample_seed=1, failure_probability=0.1.\n"
           "Writes one CSV row per trial and epsilon.\n"
           "LIST is a comma-separated selection from exact,rco,sampling. Default: all three.\n"
           "--approx-only is equivalent to --algorithms rco,sampling.\n"
           "Unselected algorithms and gaps without an exact baseline have empty CSV fields.\n"
           "Exact, when selected, is measured once per trial and shared across epsilon rows.\n";
}

template<class T>
T parse_number(std::string_view input, const char* name) {
    if (input.empty()) {
        throw std::invalid_argument(std::string("Missing value for ") + name);
    }
    T value{};
    const char* end = input.data() + input.size();
    const auto parsed = std::from_chars(input.data(), end, value);
    if (parsed.ec != std::errc{} || parsed.ptr != end) {
        throw std::invalid_argument(std::string("Invalid ") + name + ": " + std::string(input));
    }
    return value;
}

std::vector<double> parse_epsilons(std::string_view input) {
    std::vector<double> epsilons;
    while (true) {
        const auto comma = input.find(',');
        const auto epsilon = parse_number<double>(input.substr(0, comma), "epsilon");
        if (!std::isfinite(epsilon) || !(0.0 < epsilon && epsilon <= 1.0)) {
            throw std::invalid_argument("Require 0 < epsilon <= 1");
        }
        epsilons.push_back(epsilon);
        if (comma == std::string_view::npos) {
            return epsilons;
        }
        input.remove_prefix(comma + 1);
    }
}

mnd::AlgorithmSelection parse_algorithms(std::string_view input) {
    mnd::AlgorithmSelection selected{false, false, false};
    while (true) {
        const auto comma = input.find(',');
        const auto name = input.substr(0, comma);
        bool* enabled = nullptr;
        if (name == "exact") enabled = &selected.exact;
        if (name == "rco") enabled = &selected.rco;
        if (name == "sampling") enabled = &selected.sampling;
        if (!enabled) {
            throw std::invalid_argument("Use a comma-separated list of exact,rco,sampling");
        }
        if (*enabled) {
            throw std::invalid_argument("Duplicate algorithm: " + std::string(name));
        }
        *enabled = true;
        if (comma == std::string_view::npos) {
            return selected;
        }
        input.remove_prefix(comma + 1);
    }
}

Options parse_options(int argc, char** argv) {
    Options options;
    if (argc > 1 && std::string_view(argv[1]) == "--approx-only") {
        options.algorithms = {false, true, true};
        --argc;
        ++argv;
    } else if (argc > 1 && std::string_view(argv[1]) == "--algorithms") {
        if (argc < 3) {
            throw std::invalid_argument("Missing list after --algorithms");
        }
        options.algorithms = parse_algorithms(argv[2]);
        argc -= 2;
        argv += 2;
    }
    if (argc < 4 || argc > 8) {
        throw std::invalid_argument("Expected three required arguments and up to four optional arguments");
    }
    auto& p = options.parameters;
    p.n = parse_number<std::size_t>(argv[1], "n");
    p.delta = parse_number<int>(argv[2], "delta");
    if (p.delta < 1 || p.n == 0 || p.n > static_cast<std::size_t>(p.delta)) {
        throw std::invalid_argument("Require 1 <= n <= delta");
    }
    options.epsilons = parse_epsilons(argv[3]);
    if (argc > 4) options.trials = parse_number<std::uint64_t>(argv[4], "trials");
    if (argc > 5) p.point_seed = parse_number<std::uint64_t>(argv[5], "point_seed");
    if (argc > 6) p.sample_seed = parse_number<std::uint64_t>(argv[6], "sample_seed");
    if (argc > 7) p.sample_failure_probability = parse_number<double>(argv[7], "failure_probability");
    if (!std::isfinite(p.sample_failure_probability) ||
        !(0.0 < p.sample_failure_probability && p.sample_failure_probability < 1.0)) {
        throw std::invalid_argument("Require 0 < failure_probability < 1");
    }
    if (options.trials == 0) {
        throw std::invalid_argument("Require trials >= 1");
    }
    const auto last_increment = options.trials - 1;
    const auto max_seed = std::numeric_limits<std::uint64_t>::max() - last_increment;
    if (p.point_seed > max_seed || p.sample_seed > max_seed) {
        throw std::invalid_argument("A trial seed would exceed the uint64 range");
    }
    return options;
}

long double milliseconds(std::chrono::nanoseconds time) {
    return std::chrono::duration<long double, std::milli>(time).count();
}

template<class Coordinate>
struct Interval {
    Coordinate lower, upper;
    bool lower_closed, upper_closed;
};

template<class Coordinate>
void write_interval(std::ostream& out, const Interval<Coordinate>& interval) {
    out << (interval.lower_closed ? '[' : '(')
        << interval.lower << ',' << interval.upper
        << (interval.upper_closed ? ']' : ')');
}

template<class Coordinate>
void write_rectangle(std::ostream& out, const Interval<Coordinate>& x,
                     const Interval<Coordinate>& y) {
    out << '"';
    write_interval(out, x);
    out << 'x';
    write_interval(out, y);
    out << '"';
}

void write_header(std::ostream& out) {
    out << "n,delta,epsilon,trial,point_seed,sample_seed,sampling_failure_probability,"
           "exact_ms,exact_discrepancy,exact_rectangle,"
           "rco_queries,rco_grid_size,rco_oracle_build_ms,rco_compression_ms,rco_search_ms,"
           "rco_evaluation_ms,rco_discrepancy,rco_gap,rco_normalized_gap,rco_rectangle,"
           "sampling_size,sampling_x_atoms,sampling_y_atoms,sampling_search_ms,"
           "sampling_evaluation_ms,sampling_discrepancy,sampling_gap,sampling_normalized_gap,"
           "sampling_rectangle\n";
}

void write_gaps(std::ostream& out, const mnd::ScoreComparison& score, bool has_exact) {
    if (has_exact) out << score.additive_gap;
    out << ',';
    if (has_exact) out << score.normalized_gap;
}

void write_exact(std::ostream& out, const mnd::ExactMeasurement& exact) {
    const auto optimum = exact.result.maximum();
    const auto& rectangle = optimum.rectangle;
    const bool closed = optimum.boundary == exact_alg::Boundary::closed;
    out << ',' << milliseconds(exact.elapsed) << ',' << exact.discrepancy << ',';
    write_rectangle<int>(out, {rectangle.x_min, rectangle.x_max, closed, closed},
                              {rectangle.y_min, rectangle.y_max, closed, closed});
}

void write_rco(std::ostream& out, const mnd::RcoMeasurement& rco, bool has_exact) {
    out << ',' << rco.result.oracle_queries << ',' << rco.result.grid_size << ','
        << milliseconds(rco.oracle_build_time) << ',' << milliseconds(rco.compression_time) << ','
        << milliseconds(rco.search_time) << ',' << milliseconds(rco.evaluation_time) << ','
        << rco.score.discrepancy << ',';
    write_gaps(out, rco.score, has_exact);
    out << ',';
    const auto grid_coordinate = [&](int index) {
        const auto numerator = static_cast<std::int64_t>(index) * rco.result.delta;
        return std::to_string(numerator) + '/' + std::to_string(rco.result.grid_size);
    };
    const auto& grid = rco.result.rectangle;
    write_rectangle<std::string>(out, {grid_coordinate(grid.x_begin), grid_coordinate(grid.x_end), false, true},
                                      {grid_coordinate(grid.y_begin), grid_coordinate(grid.y_end), false, true});
}

void write_sampling(std::ostream& out, const mnd::SamplingMeasurement& sampling, bool has_exact) {
    const auto& sampled = sampling.result.rectangle;
    out << ',' << sampling.result.sample_size << ',' << sampling.result.x_atoms << ','
        << sampling.result.y_atoms << ',' << milliseconds(sampling.result.search_time) << ','
        << milliseconds(sampling.result.evaluation_time) << ',' << sampling.score.discrepancy << ',';
    write_gaps(out, sampling.score, has_exact);
    out << ',';
    write_rectangle<int>(out, {sampled.left, sampled.right, sampled.left_closed, sampled.right_closed},
                              {sampled.bottom, sampled.top, sampled.bottom_closed, sampled.top_closed});
}

void write_row(std::ostream& out, const mnd::SelectedExperimentResult& result, std::uint64_t trial) {
    const auto& p = result.parameters;
    out << p.n << ',' << p.delta << ',' << p.epsilon << ',' << trial << ','
        << p.point_seed << ',' << p.sample_seed << ',' << p.sample_failure_probability;

    const bool has_exact = result.exact.has_value();
    if (has_exact) write_exact(out, *result.exact);
    else out << ",,,";
    if (result.rco) write_rco(out, *result.rco, has_exact);
    else out << std::string(10, ',');
    if (result.sampling) write_sampling(out, *result.sampling, has_exact);
    else out << std::string(9, ',');
    out << '\n';
}

void run(const Options& options) {
    std::cout.imbue(std::locale::classic());
    std::cout << std::setprecision(std::numeric_limits<long double>::max_digits10);
    write_header(std::cout);
    for (std::uint64_t i = 0; i < options.trials; ++i) {
        auto p = options.parameters;
        p.point_seed += i;
        p.sample_seed += i;
        // Pair all epsilon values in this trial with the same points and seeds.
        mnd::ExperimentTrial trial(
            exact_alg::generate_unique_grid_points(p.n, p.delta, p.point_seed), p, options.algorithms);
        for (double epsilon : options.epsilons) {
            write_row(std::cout, trial.run(epsilon), i + 1);
        }
    }
    if (!std::cout.flush()) {
        throw std::runtime_error("Failed to write CSV output");
    }
}

} // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        print_usage(std::cout);
        return 0;
    }
    Options options;
    try {
        options = parse_options(argc, argv);
    } catch (const std::exception& error) {
        std::cerr << "Input error: " << error.what() << '\n';
        print_usage(std::cerr);
        return 2;
    }
    try {
        run(options);
    } catch (const std::exception& error) {
        std::cerr << "Benchmark failed: " << error.what() << '\n';
        return 1;
    }
}
