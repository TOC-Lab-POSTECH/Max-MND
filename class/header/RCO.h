// Created by Sanghwa Han
#ifndef RANGE_COUNTING_ORACLE_H
#define RANGE_COUNTING_ORACLE_H

#include "point.h"

#include <cstddef>
#include <memory>
#include <vector>

// Node for 1D range tree on x,
// storing sorted y-coordinates for all points in this node.
struct RangeTreeNode {
    int x_left, x_right; // x range covered by this node
    std::vector<int> ys; // sorted y-coordinates of points in this node
    std::unique_ptr<RangeTreeNode> left;
    std::unique_ptr<RangeTreeNode> right;
};

// Range counting oracle implemented as a range tree.
// Supports queries: count points in [x1, x2] × [y1, y2].
class RangeTree {
public:
    // Build tree from input points P.
    explicit RangeTree(const std::vector<Point>& pts);
    RangeTree(const RangeTree&) = delete;
    RangeTree& operator=(const RangeTree&) = delete;
    RangeTree(RangeTree&&) noexcept = default;
    RangeTree& operator=(RangeTree&&) noexcept = default;

    // Count points in [x1, x2] × [y1, y2], swapping reversed endpoints.
    int range_count(int x1, int x2, int y1, int y2) const;

    // Accessors for bounding box of input points. Empty trees return zero.
    int getMinX() const { return root ? root->x_left : 0; }
    int getMaxX() const { return root ? root->x_right : 0; }
    int getMinY() const { return root ? root->ys.front() : 0; }
    int getMaxY() const { return root ? root->ys.back() : 0; }

private:
    std::unique_ptr<RangeTreeNode> root;

    // Build tree recursively on [l, r) in the x-sorted points.
    static std::unique_ptr<RangeTreeNode> build(const std::vector<Point>& sorted_points,
                                                std::size_t l, std::size_t r);

    // Internal query on subtree rooted at node.
    static int query(const RangeTreeNode* node, int x1, int x2, int y1, int y2);
};

#endif // RANGE_COUNTING_ORACLE_H
