#include "approx_alg.h"

#include "RCO.h"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace mnd {
namespace {

using Score = std::int64_t;

// Counts are integers, so a merge is allowed exactly when its count is at
// most floor(tau). Check the neighboring cutoffs in case division rounded
// across an integer. The fused operation compares against the supplied epsilon.
int compression_limit(int n, double epsilon, int levels) {
    const double denominator = 8.0 * (levels + 1);
    int limit = static_cast<int>(epsilon * n / denominator);
    if (std::fma(epsilon, n, -denominator * limit) < 0) {
        --limit;
    } else if (std::fma(epsilon, n, -denominator * (limit + 1)) >= 0) {
        ++limit;
    }
    return limit;
}

struct Maximum {
    Score value;
    int start;
};

Maximum better(Maximum left, Maximum right) {
    if (right.value > left.value ||
        (right.value == left.value && right.start < left.start)) {
        return right;
    }
    return left;
}

class PrefixMaximumTree {
public:
    explicit PrefixMaximumTree(int size)
        : size_(size), nodes_(2 * static_cast<std::size_t>(size)) {}

    void reset(Score slope) {
        const auto first_leaf = static_cast<std::size_t>(size_);
        for (int start = 0; start < size_; ++start) {
            nodes_[first_leaf + static_cast<std::size_t>(start)] =
                {{slope * (size_ - start), start}, 0};
        }
        for (std::size_t node = first_leaf - 1; node > 0; --node) {
            nodes_[node] = {better(nodes_[2 * node].best, nodes_[2 * node + 1].best), 0};
        }
    }

    void add_to_prefix(int end, Score change) {
        add_to_prefix(1, 0, size_, end, change);
    }

    Maximum prefix_maximum(int end) const {
        return prefix_maximum(1, 0, size_, end);
    }

private:
    struct Node {
        Maximum best;
        Score lazy;
    };

    int size_;
    std::vector<Node> nodes_;

    // A node's best includes its own lazy increment. Its children exclude
    // that increment, which is uniform across the node's interval.
    void add_to_prefix(std::size_t node, int left, int right, int end, Score change) {
        auto& current = nodes_[node];
        if (right <= end) {
            current.best.value += change;
            current.lazy += change;
            return;
        }

        const int mid = left + (right - left) / 2;
        add_to_prefix(2 * node, left, mid, end, change);
        if (end > mid) {
            add_to_prefix(2 * node + 1, mid, right, end, change);
        }
        current.best = better(nodes_[2 * node].best, nodes_[2 * node + 1].best);
        current.best.value += current.lazy;
    }

    Maximum prefix_maximum(std::size_t node, int left, int right, int end) const {
        const auto& current = nodes_[node];
        if (right <= end) {
            return current.best;
        }

        const int mid = left + (right - left) / 2;
        Maximum best = prefix_maximum(2 * node, left, mid, end);
        if (end > mid) {
            best = better(best, prefix_maximum(2 * node + 1, mid, right, end));
        }
        best.value += current.lazy;
        return best;
    }
};

struct BinEvent {
    int prefix_end;
    Score mass;
};

bool rectangle_less(const GridRectangle& left, const GridRectangle& right) {
    return std::tie(left.x_begin, left.x_end, left.y_begin, left.y_end) <
           std::tie(right.x_begin, right.x_end, right.y_begin, right.y_end);
}

GridIntegerBounds grid_integer_bounds(const GridRectangle& rectangle, int grid_size,
                                      int delta) noexcept {
    if (rectangle.x_begin >= rectangle.x_end || rectangle.y_begin >= rectangle.y_end) {
        return {};
    }
    const auto boundary_floor = [grid_size, delta](int boundary) {
        return static_cast<Score>(boundary) * delta / grid_size;
    };
    return {static_cast<int>(boundary_floor(rectangle.x_begin) + 1),
            static_cast<int>(boundary_floor(rectangle.x_end)),
            static_cast<int>(boundary_floor(rectangle.y_begin) + 1),
            static_cast<int>(boundary_floor(rectangle.y_end))};
}

} // namespace

long double ApproxResult::discrepancy_lower_bound() const noexcept {
    return static_cast<long double>(lower_bound_numerator) / area_denominator();
}

GridIntegerBounds ApproxResult::integer_bounds() const noexcept {
    return grid_integer_bounds(rectangle, grid_size, delta);
}

std::int64_t ApproxResult::area_numerator() const noexcept {
    const Score width = static_cast<Score>(rectangle.x_end) - rectangle.x_begin;
    const Score height = static_cast<Score>(rectangle.y_end) - rectangle.y_begin;
    return width * height;
}

std::int64_t ApproxResult::area_denominator() const noexcept {
    return static_cast<Score>(grid_size) * grid_size;
}

long double ApproxResult::area_fraction() const noexcept {
    return static_cast<long double>(area_numerator()) / area_denominator();
}

CompressedXTree::CompressedXTree(const RangeTree& oracle, int n, int delta, double epsilon)
    : n_(n), delta_(delta) {
    if (n < 0 || delta < 1 || !(0.0 < epsilon && epsilon <= 1.0)) {
        throw std::invalid_argument("Expected n >= 0, delta >= 1, and 0 < epsilon <= 1");
    }

    int levels = 0;
    while (epsilon * grid_size_ < 8.0) {
        if (grid_size_ > std::numeric_limits<int>::max() / 2) {
            throw std::length_error("Epsilon requires too many grid columns");
        }
        grid_size_ *= 2;
        ++levels;
    }

    const Score area_scale = static_cast<Score>(grid_size_) * grid_size_;
    if (n_ > std::numeric_limits<Score>::max() / area_scale) {
        throw std::overflow_error("n times grid_size squared exceeds the score type");
    }

    const int merge_limit = compression_limit(n_, epsilon, levels);
    XNode root{n_, 0, {}};
    Score root_count = 0;
    for (int y = 0; y < grid_size_; ++y) {
        const int count = query_grid(oracle, {0, grid_size_, y, y + 1});
        root_count += count;
        if (n_ > merge_limit) {
            append_bin(root.bins, {y, y + 1, count}, merge_limit);
        }
    }
    if (root_count != n_) {
        throw std::invalid_argument("n differs from the oracle count in {1, ..., delta} squared");
    }
    nodes_.push_back(std::move(root));
    build_children(oracle, 0, 0, grid_size_, merge_limit);
}

void CompressedXTree::append_bin(std::vector<YBin>& bins, YBin next, int merge_limit) {
    if (!bins.empty()) {
        auto& last = bins.back();
        const Score combined = static_cast<Score>(last.count) + next.count;
        if (combined <= merge_limit) {
            last.count = static_cast<int>(combined);
            last.end = next.end;
            return;
        }
    }
    bins.push_back(next);
}

int CompressedXTree::query_grid(const RangeTree& oracle, const GridRectangle& rectangle) {
    const auto bounds = grid_integer_bounds(rectangle, grid_size_, delta_);
    if (bounds.empty()) {
        return 0;
    }

    ++oracle_queries_;
    return oracle.range_count(bounds.x_min, bounds.x_max, bounds.y_min, bounds.y_max);
}

void CompressedXTree::build_children(const RangeTree& oracle, std::size_t node,
                                     int x_begin, int x_end, int merge_limit) {
    if (nodes_[node].point_count <= merge_limit || x_end - x_begin == 1) {
        return;
    }

    const int mid = x_begin + (x_end - x_begin) / 2;
    const auto& parent_bins = nodes_[node].bins;
    std::vector<int> left_counts;
    left_counts.reserve(parent_bins.size());
    int left_total = 0;
    for (const YBin& bin : parent_bins) {
        const int left_count = query_grid(oracle, {x_begin, mid, bin.begin, bin.end});
        left_counts.push_back(left_count);
        left_total += left_count;
    }
    XNode left{left_total, 0, {}};
    XNode right{nodes_[node].point_count - left_total, 0, {}};
    // Classify each child before forming its final y-bin partition.
    for (std::size_t i = 0; i < parent_bins.size(); ++i) {
        const YBin& bin = parent_bins[i];
        if (left.point_count > merge_limit) {
            append_bin(left.bins, {bin.begin, bin.end, left_counts[i]}, merge_limit);
        }
        if (right.point_count > merge_limit) {
            append_bin(right.bins, {bin.begin, bin.end, bin.count - left_counts[i]}, merge_limit);
        }
    }
    const auto first_child = nodes_.size();
    nodes_[node].first_child = first_child;
    nodes_.push_back(std::move(left));
    nodes_.push_back(std::move(right));
    build_children(oracle, first_child, x_begin, mid, merge_limit);
    build_children(oracle, first_child + 1, mid, x_end, merge_limit);
}

ApproxResult CompressedXTree::find_best_grid_rectangle() const {
    ApproxResult best{{0, 1, 0, 1}, grid_size_, delta_, 0, oracle_queries_};
    if (n_ == 0) {
        return best;
    }

    const auto grid_size = static_cast<std::size_t>(grid_size_);
    const Score area_scale = static_cast<Score>(grid_size_) * grid_size_;
    PrefixMaximumTree point_heavy(grid_size_);
    PrefixMaximumTree area_heavy(grid_size_);
    std::vector<std::vector<BinEvent>> contained_at(grid_size + 1);
    std::vector<std::vector<BinEvent>> intersected_at(grid_size + 1);

    const auto add_events = [&](const std::vector<YBin>& bins) {
        for (const YBin& bin : bins) {
            if (bin.count == 0) {
                continue;
            }
            const Score mass = bin.count * area_scale;
            contained_at[static_cast<std::size_t>(bin.end)].push_back({bin.begin + 1, mass});
            intersected_at[static_cast<std::size_t>(bin.begin + 1)].push_back({bin.end, mass});
        }
    };

    const auto consider = [&](const GridRectangle& rectangle, Score score) {
        if (score > best.lower_bound_numerator ||
            (score == best.lower_bound_numerator && rectangle_less(rectangle, best.rectangle))) {
            best.rectangle = rectangle;
            best.lower_bound_numerator = score;
        }
    };

    for (int x_begin = 0; x_begin < grid_size_; ++x_begin) {
        for (int x_end = x_begin + 1; x_end <= grid_size_; ++x_end) {
            for (auto& events : contained_at) {
                events.clear();
            }
            for (auto& events : intersected_at) {
                events.clear();
            }

            Score light_upper_count = 0;
            // Decompose in the complete dyadic tree. Below a terminal light
            // node, retain its index as the bound for each virtual piece.
            const auto collect = [&](const auto& self, std::size_t node, int begin, int end) -> void {
                if (end <= x_begin || x_end <= begin || nodes_[node].point_count == 0) {
                    return;
                }
                const auto& current = nodes_[node];
                if (x_begin <= begin && end <= x_end) {
                    if (current.bins.empty()) {
                        light_upper_count += current.point_count;
                    } else {
                        add_events(current.bins);
                    }
                    return;
                }
                const int mid = begin + (end - begin) / 2;
                if (current.first_child != 0) {
                    self(self, current.first_child, begin, mid);
                    self(self, current.first_child + 1, mid, end);
                } else {
                    self(self, node, begin, mid);
                    self(self, node, mid, end);
                }
            };
            collect(collect, 0, 0, grid_size_);
            // At most 2(L+1) light pieces contribute at most tau each.
            const Score light_mass = light_upper_count * area_scale;

            const Score area_per_row = static_cast<Score>(n_) * (x_end - x_begin);
            // Center both bases at grid_size_ so all internal scores fit in
            // [-n * grid_size_^2, n * grid_size_^2].
            point_heavy.reset(-area_per_row);
            area_heavy.reset(area_per_row);

            for (int y_end = 1; y_end <= grid_size_; ++y_end) {
                const auto event_index = static_cast<std::size_t>(y_end);
                for (const auto& event : contained_at[event_index]) {
                    point_heavy.add_to_prefix(event.prefix_end, event.mass);
                }
                for (const auto& event : intersected_at[event_index]) {
                    area_heavy.add_to_prefix(event.prefix_end, -event.mass);
                }

                // A prefix ending at y_end admits exactly the starts s < y_end.
                const Score area_offset = area_per_row * (grid_size_ - y_end);
                const Maximum lower = point_heavy.prefix_maximum(y_end);
                consider({x_begin, x_end, lower.start, y_end}, lower.value + area_offset);
                const Maximum upper = area_heavy.prefix_maximum(y_end);
                const Score heavy_area_score = upper.value - area_offset;
                // Light mass only increases u(R). Subtract it after the
                // maximum query and only if the resulting bound is positive.
                if (heavy_area_score > light_mass) {
                    consider({x_begin, x_end, upper.start, y_end}, heavy_area_score - light_mass);
                }
            }
        }
    }
    return best;
}

ApproxResult approximate_mnd(const RangeTree& oracle, int n, int delta, double epsilon) {
    return CompressedXTree(oracle, n, delta, epsilon).find_best_grid_rectangle();
}

} // namespace mnd
