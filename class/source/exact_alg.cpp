#if __has_include("../header/exact_alg.h")
#include "../header/exact_alg.h"  // classes/source and classes/header layout.
#else
#include "exact_alg.h"            // Flat layout or a configured include directory.
#endif

#include <algorithm>
#include <cassert>
#include <limits>
#include <memory>
#include <random>
#include <set>
#include <stdexcept>
#include <utility>

namespace exact_alg {
namespace {

using Wide = ExactInteger;
static_assert(std::numeric_limits<int>::digits <= 31, "Expected at most 32-bit Point coordinates");

struct Vertex {
    int x;
    std::int64_t y;  // Signed rank in the current hull coordinate frame.
};

// A leaf-oriented AVL concatenable queue. Its leaves are the chain in x order.
// first and last include this node's shift; its children do not yet include it.
struct RopeNode;
using Rope = std::unique_ptr<RopeNode>;

struct RopeNode {
    Vertex first, last;
    std::size_t count = 1;
    int height = 1;
    std::int64_t pending = 0;
    Rope left, right;

    explicit RopeNode(Vertex point) : first(point), last(point) {}

    RopeNode(Rope a, Rope b)
        : first(a->first), last(b->last), count(a->count + b->count),
          height(1 + std::max(a->height, b->height)),
          left(std::move(a)), right(std::move(b)) {}
};

Rope leaf(Vertex point) {
    return std::make_unique<RopeNode>(point);
}

std::size_t ropeSize(const Rope& chain) {
    return chain ? chain->count : 0;
}

void shift(Rope& chain, std::int64_t dy) {
    if (!chain || dy == 0) return;
    chain->first.y += dy;
    chain->last.y += dy;
    if (chain->left) chain->pending += dy;
}

void pushShift(RopeNode& node) {
    if (node.pending != 0) {
        shift(node.left, node.pending);
        shift(node.right, node.pending);
        node.pending = 0;
    }
}

void refresh(RopeNode& node) {
    assert(node.left && node.right && node.pending == 0);
    node.first = node.left->first;
    node.last = node.right->last;
    node.count = node.left->count + node.right->count;
    node.height = 1 + std::max(node.left->height, node.right->height);
}

Rope rotateLeft(Rope node) {
    pushShift(*node);
    Rope top = std::move(node->right);
    pushShift(*top);
    node->right = std::move(top->left);
    refresh(*node);
    top->left = std::move(node);
    refresh(*top);
    return top;
}

Rope rotateRight(Rope node) {
    pushShift(*node);
    Rope top = std::move(node->left);
    pushShift(*top);
    node->left = std::move(top->right);
    refresh(*node);
    top->right = std::move(node);
    refresh(*top);
    return top;
}

Rope rebalance(Rope node) {
    refresh(*node);
    const int balance = node->left->height - node->right->height;
    if (balance > 1) {
        const auto& child = node->left;
        if (child->left->height < child->right->height)
            node->left = rotateLeft(std::move(node->left));
        return rotateRight(std::move(node));
    }
    if (balance < -1) {
        const auto& child = node->right;
        if (child->right->height < child->left->height)
            node->right = rotateRight(std::move(node->right));
        return rotateLeft(std::move(node));
    }
    return node;
}

// Concatenate two consecutive chains. Touch only the spine on the taller side.
Rope join(Rope a, Rope b) {
    if (!a) return b;
    if (!b) return a;
    if (a->height > b->height + 1) {
        pushShift(*a);
        a->right = join(std::move(a->right), std::move(b));
        return rebalance(std::move(a));
    }
    if (b->height > a->height + 1) {
        pushShift(*b);
        b->left = join(std::move(a), std::move(b->left));
        return rebalance(std::move(b));
    }
    return std::make_unique<RopeNode>(std::move(a), std::move(b));
}

// Destructive [35] split. Exactly prefixSize vertices go into the first queue.
std::pair<Rope, Rope> split(Rope root, std::size_t prefixSize) {
    assert(prefixSize <= ropeSize(root));
    if (prefixSize == 0) return {nullptr, std::move(root)};
    if (prefixSize == root->count) return {std::move(root), nullptr};
    pushShift(*root);
    Rope left = std::move(root->left);
    Rope right = std::move(root->right);
    const std::size_t leftSize = left->count;
    if (prefixSize == leftSize) return {std::move(left), std::move(right)};
    if (prefixSize < leftSize) {
        auto halves = split(std::move(left), prefixSize);
        return {std::move(halves.first), join(std::move(halves.second), std::move(right))};
    }
    auto halves = split(std::move(right), prefixSize - leftSize);
    return {join(std::move(left), std::move(halves.first)), std::move(halves.second)};
}

// Copying/descending this cursor takes O(1); reading a coordinate never pushes tags.
// At an internal node, pivot() and after() are the last vertex of the left subtree
// and the first of the right subtree, adjacent in the original chain.
class RopeCursor {
public:
    explicit RopeCursor(const Rope& root) : RopeCursor(root.get(), 0, 0) {
        assert(root);
    }

    bool isLeaf() const { return !node_->left; }

    std::size_t index() const {
        return base_ + (isLeaf() ? 0 : node_->left->count - 1);
    }

    Vertex pivot() const {
        if (isLeaf()) return translated(node_->first, offset_);
        return translated(node_->left->last, offset_ + node_->pending);
    }

    Vertex after() const {
        assert(!isLeaf());
        return translated(node_->right->first, offset_ + node_->pending);
    }

    RopeCursor left() const {
        assert(!isLeaf());
        return RopeCursor(node_->left.get(), base_, offset_ + node_->pending);
    }

    RopeCursor right() const {
        assert(!isLeaf());
        return RopeCursor(node_->right.get(), base_ + node_->left->count,
                          offset_ + node_->pending);
    }

private:
    const RopeNode* node_;
    std::size_t base_;
    std::int64_t offset_;

    RopeCursor(const RopeNode* node, std::size_t base, std::int64_t offset)
        : node_(node), base_(base), offset_(offset) {}

    static Vertex translated(Vertex point, std::int64_t dy) {
        point.y += dy;
        return point;
    }
};

// On an upper concave chain the slope of successive edges never increases.
// A tie at a subtree boundary permits choosing its left side.
Vertex maximize(const Rope& chain, const Wide& coeffX, const Wide& coeffY) {
    assert(chain && coeffY > 0);
    RopeCursor cursor(chain);
    while (!cursor.isLeaf()) {
        Vertex a = cursor.pivot(), b = cursor.after();
        const Wide gain = coeffX * (std::int64_t(b.x) - a.x) + coeffY * (b.y - a.y);
        cursor = gain > 0 ? cursor.right() : cursor.left();
    }
    return cursor.pivot();
}

// A common upper tangent has some slope s. On the vertical separator X, its
// height is max(y + s*(X-x)) on each chain. The left maximum strictly
// increases with s; the right maximum strictly decreases. Their intersection
// is the bridge slope. All comparisons below are exact (no divisions).
struct BridgeSlope {
    std::int64_t dy;
    std::int64_t dx; // positive because each chain is in increasing x order
};

BridgeSlope bridgeSlope(Vertex p, Vertex q) {
    return {q.y - p.y, std::int64_t(q.x) - p.x};
}

// At the slope of an edge on a concave upper chain, its supporting line
// touches both endpoints. Return its height at X scaled by 2*edge.dx.
Wide bridgeHeightNumerator(Vertex p, BridgeSlope edge, std::int64_t twiceX) {
    return Wide(2) * p.y * edge.dx + Wide(edge.dy) * (twiceX - 2LL * p.x);
}

// Sign of (a.y - slope*a.x) - (b.y - slope*b.x), scaled by slope.dx.
Wide bridgeInterceptDifference(Vertex a, Vertex b, BridgeSlope slope) {
    return Wide(a.y - b.y) * slope.dx - Wide(slope.dy) * (std::int64_t(a.x) - b.x);
}

// The returned indices retain the left prefix and the right suffix, contacts
// included. On a common straight edge retain its two outermost contacts.
std::pair<std::size_t, std::size_t> upperBridge(const Rope& leftChain,
                                                const Rope& rightChain) {
    const std::int64_t twiceX = std::int64_t(leftChain->last.x) + rightChain->first.x;
    RopeCursor a(leftChain);
    RopeCursor b(rightChain);
    while (!a.isLeaf() || !b.isLeaf()) {
        const Vertex p = a.pivot();
        const Vertex q = b.pivot();
        // Once one contact is fixed, its line gives the same unique crossing
        // with the other envelope, so a single-chain descent completes the search.
        if (a.isLeaf()) {
            const auto edge = bridgeSlope(q, b.after());
            b = bridgeInterceptDifference(p, q, edge) < 0 ? b.left() : b.right();
            continue;
        }
        const auto edgeA = bridgeSlope(p, a.after());
        if (b.isLeaf()) {
            a = bridgeInterceptDifference(p, q, edgeA) <= 0 ? a.left() : a.right();
            continue;
        }

        const auto edgeB = bridgeSlope(q, b.after());
        const Wide slopeOrder = Wide(edgeA.dy) * edgeB.dx - Wide(edgeB.dy) * edgeA.dx;
        const Wide heightOrder =
            bridgeHeightNumerator(p, edgeA, twiceX) * edgeB.dx -
            bridgeHeightNumerator(q, edgeB, twiceX) * edgeA.dx;
        // For an upper chain, a larger slope selects a smaller x. At least
        // one pivot falls strictly on a known side of the common slope.
        if (slopeOrder < 0) {
            if (heightOrder <= 0) a = a.left();
            else b = b.right();
        } else if (slopeOrder > 0) {
            if (heightOrder >= 0) a = a.right();
            else b = b.left();
        } else if (heightOrder < 0) {
            a = a.left();
            b = b.left();
        } else if (heightOrder > 0) {
            a = a.right();
            b = b.right();
        } else {
            a = a.left();
            b = b.right();
        }
    }
    return {a.index(), b.index()};
}

// [35] primary tree: leaves store all x values. Each node holds one queue;
// it is either the whole chain (while exposed) or a residual fragment Q*.
// Reflect rank in y for lower-hull queries so only upper-hull code is needed.
struct RankNode;
using RankTree = std::unique_ptr<RankNode>;
struct RankNode {
    int maxX = 0;
    int height = 1;
    std::int64_t points = 1;       // All input leaves, including hidden vertices.
    std::size_t contribution = 0;  // B(v): hull vertices given to the parent.
    Rope chain;
    RankTree left, right;

    RankNode(int x, int sign) : maxX(x), chain(leaf(Vertex{x, sign})) {}
    RankNode(RankTree a, RankTree b) : left(std::move(a)), right(std::move(b)) {}
    bool isLeaf() const { return !left; }
};

class RankHull {
public:
    explicit RankHull(int rankSign) : sign_(rankSign) { assert(sign_ == 1 || sign_ == -1); }

    std::int64_t size() const { return root_ ? root_->points : 0; }
    Vertex best(const Wide& coeffX, const Wide& coeffY) const {
        return maximize(root_->chain, coeffX, coeffY);
    }

    void insert(int x) {
        if (contains(x)) throw std::invalid_argument("duplicate hull coordinate");
        insertAt(root_, x);
    }

    // Algorithm 3 only inserts during each sweep. The same DOWN/UP update
    // also supports deletion; a hidden chain piece can then reappear.
    void erase(int x) {
        if (!contains(x)) throw std::invalid_argument("missing hull coordinate");
        eraseAt(root_, x);
    }

private:
    int sign_;
    RankTree root_;

    bool contains(int x) const {
        const RankNode* node = root_.get();
        if (!node) return false;
        while (!node->isLeaf())
            node = x <= node->left->maxX ? node->left.get() : node->right.get();
        return node->maxX == x;
    }

    // Both child residuals are in CHILD-local signed rank coordinates.
    // Split the full parent chain at its old bridge, then undo the right
    // child's rank offset before gluing that child's suffix back into place.
    void down(RankNode& parent) const {
        RankNode& l = *parent.left;
        RankNode& r = *parent.right;
        assert(ropeSize(parent.chain) == l.contribution + r.contribution);
        auto kept = split(std::move(parent.chain), l.contribution);
        shift(kept.second, -sign_ * l.points);
        l.chain = join(std::move(kept.first), std::move(l.chain));
        r.chain = join(std::move(r.chain), std::move(kept.second));
    }

    // Both children enter with complete hulls in their own local frames.
    // Their lifted ranks in the parent are rank_L and |L|+rank_R.
    void up(RankNode& parent) const {
        RankNode& l = *parent.left;
        RankNode& r = *parent.right;
        const std::int64_t offset = sign_ * l.points;
        shift(r.chain, offset);
        const auto contacts = upperBridge(l.chain, r.chain);
        l.contribution = contacts.first + 1;
        r.contribution = ropeSize(r.chain) - contacts.second;
        auto lParts = split(std::move(l.chain), l.contribution);
        auto rParts = split(std::move(r.chain), contacts.second);
        parent.chain = join(std::move(lParts.first), std::move(rParts.second));
        l.chain = std::move(lParts.second);
        r.chain = std::move(rParts.first);
        shift(r.chain, -offset);

        parent.points = l.points + r.points;
        parent.maxX = r.maxX;
        parent.height = 1 + std::max(l.height, r.height);
    }

    static int balance(const RankTree& node) {
        return node->isLeaf() ? 0 : node->left->height - node->right->height;
    }

    // Expose both affected levels before changing the partition of the
    // leaves. For (A,(B,C)) -> ((A,B),C), rebuild A+B, then (A+B)+C.
    void rotateOuterLeft(RankTree& node) const {
        down(*node);
        RankTree top = std::move(node->right);
        down(*top);
        node->right = std::move(top->left);
        up(*node);
        top->left = std::move(node);
        up(*top);
        node = std::move(top);
    }

    void rotateOuterRight(RankTree& node) const {
        down(*node);
        RankTree top = std::move(node->left);
        down(*top);
        node->left = std::move(top->right);
        up(*node);
        top->right = std::move(node);
        up(*top);
        node = std::move(top);
    }

    void restore(RankTree& node) const {
        up(*node);
        const int skew = balance(node);
        if (skew > 1) {
            if (balance(node->left) < 0) {
                down(*node);
                rotateOuterLeft(node->left);
                up(*node);
            }
            rotateOuterRight(node);
        } else if (skew < -1) {
            if (balance(node->right) > 0) {
                down(*node);
                rotateOuterRight(node->right);
                up(*node);
            }
            rotateOuterLeft(node);
        }
    }

    void insertAt(RankTree& node, int x) {
        if (!node) {
            node = std::make_unique<RankNode>(x, sign_);
            return;
        }
        if (node->isLeaf()) {
            RankTree a = std::make_unique<RankNode>(x, sign_);
            RankTree b = std::move(node);
            if (a->maxX > b->maxX) std::swap(a, b);
            node = std::make_unique<RankNode>(std::move(a), std::move(b));
            up(*node);
            return;
        }
        down(*node);
        insertAt(x <= node->left->maxX ? node->left : node->right, x);
        restore(node);
    }

    void eraseAt(RankTree& node, int x) {
        if (node->isLeaf()) {
            node.reset();
            return;
        }
        down(*node);
        eraseAt(x <= node->left->maxX ? node->left : node->right, x);
        if (!node->left || !node->right) {
            RankTree survivor = node->left ? std::move(node->left) : std::move(node->right);
            node = std::move(survivor);
        } else {
            restore(node);
        }
    }
};

// All scores in the sweeps have the positive common denominator n * delta^2.
// Only the two chosen endpoints and their counts need to leave a hull query.
struct SideChoice {
    int x;
    std::int64_t count;
    Wide score;
};

struct SweepScale {
    int delta;
    std::int64_t n;
    Wide deltaSquared;
};

void keepBetter(Optimum& best, int left, int bottom, int right, int top,
                std::int64_t count, const Wide& numerator) {
    if (numerator > best.numerator) {
        best.rectangle = {left, bottom, right, top};
        best.count = static_cast<std::size_t>(count);
        best.numerator = numerator;
    }
}

// A side is queried on the upper hull of (x, sign * ascending rank).
// sign = -1 for a closed left suffix or open right prefix; +1 otherwise.
SideChoice closedSide(const RankHull& side, bool left, int anchorX, Wide widthCost,
                      Wide pointGain) {
    SideChoice best{anchorX, 0, 0}; // This side can stop at the anchor.
    if (side.size() == 0) return best;
    const Vertex v = side.best(left ? widthCost : -widthCost, pointGain);
    const std::int64_t count = left ? side.size() + v.y + 1 : v.y;
    const int width = left ? anchorX - v.x : v.x - anchorX;
    const Wide score = count * pointGain - width * widthCost;
    if (score > best.score) best = {v.x, count, score};
    return best;
}

void insertOnSide(RankHull& left, RankHull& right, int anchorX, int x) {
    if (x < anchorX) left.insert(x);
    else right.insert(x); // Precondition: pairwise distinct input x coordinates.
}

Optimum denseSweep(const std::vector<Point>& byY, int delta) {
    const SweepScale data{delta, static_cast<std::int64_t>(byY.size()), Wide(delta) * delta};
    Optimum best{{0, 0, 0, 0}, Boundary::closed, 0, 0};
    for (std::size_t b = 0; b < byY.size(); ++b) {
        const Point anchor = byY[b];
        RankHull left(-1), right(+1);
        // The zero-height, zero-width closed rectangle contains its anchor.
        keepBetter(best, anchor.x, anchor.y, anchor.x, anchor.y, 1, data.deltaSquared);
        for (std::size_t t = b + 1; t < byY.size(); ++t) {
            const Point& event = byY[t];
            insertOnSide(left, right, anchor.x, event.x); // Closed top is counted.
            const Wide widthCost = Wide(data.n) * (event.y - anchor.y);
            const SideChoice l = closedSide(left, true, anchor.x, widthCost, data.deltaSquared);
            const SideChoice r = closedSide(right, false, anchor.x, widthCost, data.deltaSquared);
            keepBetter(best, l.x, anchor.y, r.x, event.y, 1 + l.count + r.count,
                          data.deltaSquared + l.score + r.score);
        }
    }
    return best;
}

SideChoice openSide(const RankHull& side, bool left, int anchorX, int wallX,
                    Wide widthGain, Wide pointCost) {
    const int wallWidth = left ? anchorX - wallX : wallX - anchorX;
    SideChoice best{wallX, side.size(), wallWidth * widthGain - side.size() * pointCost};
    if (side.size() == 0) return best;
    const Vertex v = side.best(left ? -widthGain : widthGain, pointCost);
    // Open endpoints exclude the chosen support point itself.
    const std::int64_t count = left ? side.size() - v.y : -v.y - 1;
    const int width = left ? anchorX - v.x : v.x - anchorX;
    const Wide score = width * widthGain - count * pointCost;
    if (score > best.score) best = {v.x, count, score};
    return best;
}

// For bottom = 0 there need not be a support point. A left-to-right prefix
// maximum solves each fixed open band in one pass: for endpoints l < r,
// score = (n*h*r - D^2*count(x<r)) + (D^2*count(x<=l) - n*h*l).
void openBottomWall(int top, const std::vector<Point>& interiorByX,
                    const SweepScale& data, Optimum& best) {
    const Wide widthGain = Wide(data.n) * top;
    int bestLeft = 0;
    std::int64_t bestLeftPrefix = 0, prefix = 0;
    Wide bestLeftTerm = 0;
    auto evaluateRight = [&](int x) {
        const Wide score = widthGain * x - data.deltaSquared * prefix + bestLeftTerm;
        keepBetter(best, bestLeft, 0, x, top, prefix - bestLeftPrefix, score);
    };
    for (const Point& p : interiorByX) {
        if (p.y >= top) continue;
        evaluateRight(p.x); // prefix excludes p.x.
        ++prefix;
        const Wide term = data.deltaSquared * prefix - widthGain * p.x;
        if (term > bestLeftTerm) {
            bestLeftTerm = term;
            bestLeftPrefix = prefix;
            bestLeft = p.x;
        }
    }
    evaluateRight(data.delta);
}

Optimum sparseSweep(const std::vector<Point>& byY, int delta) {
    const SweepScale data{delta, static_cast<std::int64_t>(byY.size()), Wide(delta) * delta};
    Optimum best{{0, 0, 0, 0}, Boundary::open, 0, 0};
    // No point on a domain wall can be strictly inside a subrectangle.
    // It also cannot support a non-domain side in that side's relative interior.
    // Such points still count toward the original denominator n.
    std::vector<Point> interior;
    for (const Point& p : byY) {
        if (0 < p.x && p.x < data.delta && 0 < p.y && p.y < data.delta)
            interior.push_back(p);
    }
    auto interiorByX = interior;
    std::sort(interiorByX.begin(), interiorByX.end(),
              [](const Point& a, const Point& b) { return a.x < b.x; });

    // Cover all maximizers whose bottom side is the domain wall.
    for (const Point& p : interior) openBottomWall(p.y, interiorByX, data, best);
    openBottomWall(data.delta, interiorByX, data, best);

    // Every other positive-area maximizer has an input point in the relative
    // interior of its bottom side; otherwise the bottom can expand outward.
    for (std::size_t b = 0; b < interior.size(); ++b) {
        const Point anchor = interior[b];
        RankHull left(+1), right(-1);
        auto evaluateTop = [&](int top) {
            const Wide widthGain = Wide(data.n) * (top - anchor.y);
            const SideChoice l = openSide(left, true, anchor.x, 0, widthGain, data.deltaSquared);
            const SideChoice r = openSide(right, false, anchor.x, data.delta, widthGain, data.deltaSquared);
            keepBetter(best, l.x, anchor.y, r.x, top, l.count + r.count, l.score + r.score);
        };
        for (std::size_t t = b + 1; t < interior.size(); ++t) {
            evaluateTop(interior[t].y); // Open top excludes this event.
            insertOnSide(left, right, anchor.x, interior[t].x);
        }
        evaluateTop(data.delta);
    }
    return best;
}

// Floyd's sampling without replacement. Storage is O(n) even for INT_MAX delta.
std::vector<int> sampleAxis(std::size_t n, int first, int last, std::mt19937_64& rng) {
    const std::int64_t population = std::int64_t(last) - first + 1;
    std::set<int> selected;
    for (std::int64_t j = population - static_cast<std::int64_t>(n); j < population; ++j) {
        const int bound = static_cast<int>(first + j);
        const int t = std::uniform_int_distribution<int>(first, bound)(rng);
        if (!selected.insert(t).second) selected.insert(bound);
    }
    std::vector<int> values(selected.begin(), selected.end());
    std::shuffle(values.begin(), values.end(), rng);
    return values;
}

std::vector<Point> generatePoints(std::size_t n, int first, int last, std::uint64_t seed) {
    std::mt19937_64 rng(seed);
    auto xs = sampleAxis(n, first, last, rng);
    auto ys = sampleAxis(n, first, last, rng);
    std::vector<Point> points;
    points.reserve(n);
    for (std::size_t i = 0; i < n; ++i) points.emplace_back(xs[i], ys[i]);
    return points;
}

void checkCapacity(std::size_t n, int delta) {
    if (delta <= 0) throw std::invalid_argument("delta must be positive");
    if (n > std::uint64_t(delta) + 1)
        throw std::invalid_argument("unique coordinates require n <= delta + 1");
}

}  // namespace

Optimum Result::maximum() const {
    return d_o.numerator >= d_l.numerator ? d_o : d_l;
}

long double Result::normalized(const Optimum& optimum) const {
    return static_cast<long double>(optimum.numerator) / static_cast<long double>(denominator);
}

std::string to_decimal(ExactInteger value) {
#if !defined(__SIZEOF_INT128__)
    return value.decimal();
#else
    const bool negative = value < 0;
    std::string digits;
    do {
        int digit = static_cast<int>(value % 10);
        if (digit < 0) digit = -digit;
        digits.push_back(static_cast<char>('0' + digit));
        value /= 10;
    } while (value != 0);
    if (negative) digits.push_back('-');
    std::reverse(digits.begin(), digits.end());
    return digits;
#endif
}

Result maximum_numerical_discrepancy(const std::vector<Point>& points, int delta) {
    checkCapacity(points.size(), delta);
    if (points.empty()) throw std::invalid_argument("the point set must be nonempty");
    std::vector<int> xs;
    xs.reserve(points.size());
    for (const Point& p : points) {
        if (p.x < 0 || p.x > delta || p.y < 0 || p.y > delta)
            throw std::invalid_argument("point outside [0,delta]^2");
        if (p.w != 1.0) throw std::invalid_argument("this algorithm requires unit weights");
        xs.push_back(p.x);
    }
    std::sort(xs.begin(), xs.end());
    if (std::adjacent_find(xs.begin(), xs.end()) != xs.end())
        throw std::invalid_argument("x coordinates must be distinct");
    auto byY = points;
    std::sort(byY.begin(), byY.end(), [](const Point& a, const Point& b) { return a.y < b.y; });
    for (std::size_t i = 1; i < byY.size(); ++i)
        if (byY[i - 1].y == byY[i].y) throw std::invalid_argument("y coordinates must be distinct");

    return {denseSweep(byY, delta), sparseSweep(byY, delta), Wide(points.size()) * delta * delta};
}

std::vector<Point> generate_unique_points(std::size_t n, int delta, std::uint64_t seed) {
    checkCapacity(n, delta);
    return generatePoints(n, 0, delta, seed);
}

std::vector<Point> generate_unique_grid_points(std::size_t n, int delta, std::uint64_t seed) {
    if (delta <= 0 || n > static_cast<std::size_t>(delta)) {
        throw std::invalid_argument("require delta > 0 and n <= delta on {1,...,delta}");
    }
    return generatePoints(n, 1, delta, seed);
}

}  // namespace exact_alg

// Optional standalone example. By default the translation unit defines no main.
#ifdef EXACT_ALG_MAIN
#include <charconv>
#include <iomanip>
#include <iostream>
#include <string_view>

namespace {
template <typename T>
T parseArgument(std::string_view input) {
    T value{};
    const auto result = std::from_chars(input.data(), input.data() + input.size(), value);
    if (result.ec != std::errc{} || result.ptr != input.data() + input.size())
        throw std::invalid_argument("arguments must be integers in range");
    return value;
}

void printOptimum(const char* label, const exact_alg::Optimum& optimum,
                  const exact_alg::Result& result) {
    const auto& r = optimum.rectangle;
    const bool closed = optimum.boundary == exact_alg::Boundary::closed;
    const char begin = closed ? '[' : '(';
    const char end = closed ? ']' : ')';
    std::cout << label << " = " << exact_alg::to_decimal(optimum.numerator) << '/'
              << exact_alg::to_decimal(result.denominator) << " = "
              << std::setprecision(12) << result.normalized(optimum)
              << "  rectangle " << begin << r.x_min << ',' << r.x_max << end
              << " x " << begin << r.y_min << ',' << r.y_max << end
              << "  count " << optimum.count << '\n';
}
}  // namespace

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "Usage: exact_demo n delta seed\n";
        return 1;
    }
    try {
        const auto n = parseArgument<std::size_t>(argv[1]);
        const auto delta = parseArgument<int>(argv[2]);
        const auto seed = parseArgument<std::uint64_t>(argv[3]);
        auto points = exact_alg::generate_unique_points(n, delta, seed);
        auto result = exact_alg::maximum_numerical_discrepancy(points, delta);
        printOptimum("D_o (closed)", result.d_o, result);
        printOptimum("D_l (open)", result.d_l, result);
        printOptimum("maximum", result.maximum(), result);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
#endif
