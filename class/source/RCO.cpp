#include "RCO.h"

#include <algorithm>
#include <iterator>
#include <limits>
#include <stdexcept>

RangeTree::RangeTree(const std::vector<Point>& pts) {
    if (pts.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        throw std::length_error("RangeTree count exceeds int capacity");
    }
    if (pts.empty()) {
        return;
    }

    auto sorted_points = pts;
    std::sort(sorted_points.begin(), sorted_points.end(), [](const Point& a, const Point& b) {
        if (a.x != b.x) {
            return a.x < b.x;
        }
        return a.y < b.y;
    });

    root = build(sorted_points, 0, sorted_points.size());
}

std::unique_ptr<RangeTreeNode> RangeTree::build(const std::vector<Point>& sorted_points,
                                               std::size_t l, std::size_t r) {
    auto node = std::make_unique<RangeTreeNode>();
    node->x_left = sorted_points[l].x;
    node->x_right = sorted_points[r - 1].x;
    if (r - l == 1) {
        node->ys.push_back(sorted_points[l].y);
        return node;
    }

    const auto mid = l + (r - l) / 2;
    node->left = build(sorted_points, l, mid);
    node->right = build(sorted_points, mid, r);
    const auto& left_ys = node->left->ys;
    const auto& right_ys = node->right->ys;
    node->ys.reserve(r - l);
    std::merge(left_ys.begin(), left_ys.end(), right_ys.begin(), right_ys.end(),
               std::back_inserter(node->ys));
    return node;
}

int RangeTree::range_count(int x1, int x2, int y1, int y2) const {
    if (x1 > x2) {
        std::swap(x1, x2);
    }
    if (y1 > y2) {
        std::swap(y1, y2);
    }
    return query(root.get(), x1, x2, y1, y2);
}

int RangeTree::query(const RangeTreeNode* node, int x1, int x2, int y1, int y2) {
    if (!node || node->x_right < x1 || node->x_left > x2) {
        return 0;
    }
    if (x1 <= node->x_left && node->x_right <= x2) {
        const auto lo = std::lower_bound(node->ys.begin(), node->ys.end(), y1);
        const auto hi = std::upper_bound(lo, node->ys.end(), y2);
        return static_cast<int>(hi - lo);
    }
    return query(node->left.get(), x1, x2, y1, y2)
         + query(node->right.get(), x1, x2, y1, y2);
}
