#ifndef MND_APPROX_ALG_H
#define MND_APPROX_ALG_H

#include <cstddef>
#include <cstdint>
#include <vector>

class RangeTree;

namespace mnd {

// Cell indices are half-open. The geometric interval of [begin, end) is
// (begin * delta / grid_size, end * delta / grid_size] on each axis.
struct GridRectangle {
    int x_begin;
    int x_end;
    int y_begin;
    int y_end;
};

// Closed lattice bounds of a geometric grid rectangle. A positive-area
// grid rectangle can still have empty lattice bounds.
struct GridIntegerBounds {
    int x_min = 1;
    int x_max = 0;
    int y_min = 1;
    int y_max = 0;

    bool empty() const noexcept { return x_min > x_max || y_min > y_max; }
};

struct ApproxResult {
    GridRectangle rectangle{};
    int grid_size = 1;
    int delta = 1;
    std::int64_t lower_bound_numerator = 0; // Discrepancy lower bound times grid_size squared.
    std::uint64_t oracle_queries = 0;

    long double discrepancy_lower_bound() const noexcept;
    GridIntegerBounds integer_bounds() const noexcept;

    // Exact relative area = area_numerator() / area_denominator().
    std::int64_t area_numerator() const noexcept;
    std::int64_t area_denominator() const noexcept;
    long double area_fraction() const noexcept;
};

class CompressedXTree {
public:
    // The oracle contains n points in {1, ..., delta} squared. Requires
    // n >= 0, delta >= 1, and 0 < epsilon <= 1. The oracle is used only here.
    CompressedXTree(const RangeTree& oracle, int n, int delta, double epsilon);

    // Maximizes the Section 2.2 lower bound. Ties use lexicographic order
    // on (x_begin, x_end, y_begin, y_end).
    ApproxResult find_best_grid_rectangle() const;

private:
    struct YBin {
        int begin;
        int end;
        int count;
    };

    struct XNode {
        int point_count;
        std::size_t first_child = 0; // Zero if terminal. Children are stored consecutively.
        std::vector<YBin> bins;       // Empty at light nodes.
    };

    static void append_bin(std::vector<YBin>& bins, YBin next, int merge_limit);
    int query_grid(const RangeTree& oracle, const GridRectangle& rectangle);
    void build_children(const RangeTree& oracle, std::size_t node,
                        int x_begin, int x_end, int merge_limit);

    int n_;
    int delta_;
    int grid_size_ = 1;
    std::uint64_t oracle_queries_ = 0;
    // Only nodes reached by the threshold-based construction are stored.
    std::vector<XNode> nodes_;
};

ApproxResult approximate_mnd(const RangeTree& oracle, int n, int delta, double epsilon);

} // namespace mnd

#endif // MND_APPROX_ALG_H
