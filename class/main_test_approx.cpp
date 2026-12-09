#include "RCO.h"
#include "approx_alg.h"

#include <algorithm>
#include <charconv>
#include <chrono>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;
using Score = std::int64_t;

struct Options {
    int n;
    int delta;
    std::vector<double> epsilons;
    std::uint64_t trials = 1;
    std::uint64_t seed = 0;
};

void print_usage(std::ostream& out) {
    out << "Usage: main_test_approx n delta epsilon[,epsilon...] [trials] [point_seed]\n"
           "       main_test_approx --self-test\n"
           "Requires 1 <= n <= delta, 0 < epsilon <= 1, and trials >= 1.\n"
           "Defaults: trials=1, point_seed=0. One CSV row per trial and epsilon.\n";
}

template<class T>
T parse_number(std::string_view input, const char* name) {
    if (input.empty()) {
        throw std::invalid_argument(std::string("Missing value for ") + name);
    }
    T value{};
    const auto end = input.data() + input.size();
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
        if (!(0.0 < epsilon && epsilon <= 1.0)) {
            throw std::invalid_argument("Require 0 < epsilon <= 1");
        }
        epsilons.push_back(epsilon);
        if (comma == std::string_view::npos) {
            return epsilons;
        }
        input.remove_prefix(comma + 1);
    }
}

Options parse_options(int argc, char** argv) {
    if (argc < 4 || argc > 6) {
        throw std::invalid_argument("Expected n, delta, epsilon list, and up to two optional arguments");
    }
    const auto n = parse_number<int>(argv[1], "n");
    const auto delta = parse_number<int>(argv[2], "delta");
    if (n < 1 || delta < n) {
        throw std::invalid_argument("Require 1 <= n <= delta for distinct x and y coordinates");
    }
    Options options{n, delta, parse_epsilons(argv[3])};
    if (argc > 4) options.trials = parse_number<std::uint64_t>(argv[4], "trials");
    if (argc > 5) options.seed = parse_number<std::uint64_t>(argv[5], "point_seed");
    if (options.trials == 0) {
        throw std::invalid_argument("Require trials >= 1");
    }
    if (options.seed > std::numeric_limits<std::uint64_t>::max() - (options.trials - 1)) {
        throw std::invalid_argument("A trial seed would exceed the uint64 range");
    }
    return options;
}

std::vector<int> sample_axis(int n, int delta, std::mt19937_64& rng) {
    // Floyd sampling on [1, delta], using the experiment's ordering and RNG.
    std::set<int> selected;
    for (Score j = Score(delta) - n + 1; j <= delta; ++j) {
        const int bound = static_cast<int>(j);
        const int coordinate = std::uniform_int_distribution<int>(1, bound)(rng);
        if (!selected.insert(coordinate).second) selected.insert(bound);
    }
    std::vector<int> coordinates(selected.begin(), selected.end());
    std::shuffle(coordinates.begin(), coordinates.end(), rng);
    return coordinates;
}

std::vector<Point> make_points(int n, int delta, std::uint64_t seed) {
    std::mt19937_64 rng(seed);
    const auto xs = sample_axis(n, delta, rng);
    const auto ys = sample_axis(n, delta, rng);
    std::vector<Point> points;
    points.reserve(xs.size());
    for (std::size_t i = 0; i < xs.size(); ++i) {
        points.emplace_back(xs[i], ys[i]);
    }
    return points;
}

long double milliseconds(Clock::time_point start, Clock::time_point end) {
    return std::chrono::duration<long double, std::milli>(end - start).count();
}

struct Measurement {
    mnd::ApproxResult result;
    Score point_count;
    Score discrepancy_numerator;
    long double compression_ms, search_ms, evaluation_ms;
};

Measurement measure(const std::vector<Point>& points, const RangeTree& oracle, int delta,
                    double epsilon) {
    const auto n = static_cast<int>(points.size());
    const auto start = Clock::now();
    const mnd::CompressedXTree tree(oracle, n, delta, epsilon);
    const auto built = Clock::now();
    const auto result = tree.find_best_grid_rectangle();
    const auto found = Clock::now();

    // Recount independently using the original points. This adds no oracle query.
    const auto bounds = result.integer_bounds();
    Score count = 0;
    if (!bounds.empty()) {
        for (const auto& p : points) {
            count += bounds.x_min <= p.x && p.x <= bounds.x_max &&
                     bounds.y_min <= p.y && p.y <= bounds.y_max;
        }
    }
    const auto signed_score = count * result.area_denominator() - n * result.area_numerator();
    const auto discrepancy = signed_score < 0 ? -signed_score : signed_score;
    if (result.lower_bound_numerator < 0 || result.lower_bound_numerator > discrepancy) {
        throw std::logic_error("Discrepancy lower bound exceeds the independently recounted discrepancy");
    }
    return {result, count, discrepancy, milliseconds(start, built), milliseconds(built, found),
            milliseconds(found, Clock::now())};
}

void write_row(std::ostream& out, const Options& p, double epsilon, std::uint64_t trial,
               std::uint64_t seed, long double oracle_ms, const Measurement& measurement) {
    const auto& r = measurement.result;
    const auto& rect = r.rectangle;
    const auto coordinate = [&](int index) { return Score(index) * r.delta; };
    out << p.n << ',' << p.delta << ',' << epsilon << ',' << trial << ',' << seed << ','
        << r.oracle_queries << ',' << r.grid_size << ',' << oracle_ms << ','
        << measurement.compression_ms << ',' << measurement.search_ms << ','
        << measurement.evaluation_ms << ',' << measurement.point_count << ','
        << r.area_fraction() << ',' << r.discrepancy_lower_bound() << ','
        << static_cast<long double>(measurement.discrepancy_numerator) / r.area_denominator()
        << ",\"(" << coordinate(rect.x_begin) << '/' << r.grid_size
        << ',' << coordinate(rect.x_end) << '/' << r.grid_size
        << "]x(" << coordinate(rect.y_begin) << '/' << r.grid_size
        << ',' << coordinate(rect.y_end) << '/' << r.grid_size << "]\"\n";
}

void run(const Options& options) {
    std::cout.imbue(std::locale::classic());
    std::cout << std::setprecision(std::numeric_limits<long double>::max_digits10);
    std::cout << "n,delta,epsilon,trial,point_seed,rco_queries,rco_grid_size,rco_oracle_build_ms,"
                 "rco_compression_ms,rco_search_ms,rco_evaluation_ms,rco_point_count,"
                 "rco_area_fraction,rco_lower_bound,rco_discrepancy,rco_rectangle\n";
    for (std::uint64_t i = 0; i < options.trials; ++i) {
        const auto seed = options.seed + i;
        const auto points = make_points(options.n, options.delta, seed);
        const auto start = Clock::now();
        const RangeTree oracle(points);
        const auto oracle_ms = milliseconds(start, Clock::now());
        for (double epsilon : options.epsilons) {
            write_row(std::cout, options, epsilon, i + 1, seed, oracle_ms,
                      measure(points, oracle, options.delta, epsilon));
        }
    }
    if (!std::cout.flush()) {
        throw std::runtime_error("Failed to write CSV output");
    }
}

void self_test() {
    // M=8 and tau=1. The right half holds one point, so it is a nonempty
    // light internal interval of the complete dyadic tree and must not split.
    constexpr int delta = 256;
    std::vector<Point> points;
    for (int i = 1; i <= 31; ++i) points.emplace_back(i, i);
    points.emplace_back(200, 32);
    const RangeTree oracle(points);
    const auto measurement = measure(points, oracle, delta, 1.0);
    const auto& r = measurement.result;
    const auto& rect = r.rectangle;
    if (r.grid_size != 8 || r.oracle_queries != 14 ||
        rect.x_begin != 0 || rect.x_end != 1 || rect.y_begin != 0 || rect.y_end != 1 ||
        measurement.point_count != 31 || r.lower_bound_numerator != 1952 ||
        measurement.discrepancy_numerator != 1952) {
        throw std::logic_error("The deterministic light-node pruning test failed");
    }
    std::cout << "PASS: M=8, oracle queries=14, points in returned rectangle=31, discrepancy=30.5\n";
}

} // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        print_usage(std::cout);
        return 0;
    }
    try {
        if (argc == 2 && std::string_view(argv[1]) == "--self-test") {
            self_test();
        } else {
            run(parse_options(argc, argv));
        }
    } catch (const std::invalid_argument& error) {
        std::cerr << "Input error: " << error.what() << '\n';
        print_usage(std::cerr);
        return 2;
    } catch (const std::exception& error) {
        std::cerr << "Test failed: " << error.what() << '\n';
        return 1;
    }
}
