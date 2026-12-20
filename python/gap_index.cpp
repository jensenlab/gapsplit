// Online equivalent of sorting each eligible reaction's observed values and
// FVA endpoints, then choosing the first largest adjacent difference.
// The caller supplies only accepted, range-clamped rows, in sampling order.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <vector>

#ifdef __FAST_MATH__
#error "GapSplit needs strict double-precision comparisons and subtraction"
#endif

namespace {
using Id = std::uint32_t;

// Each tree node represents one nonempty interval [lo, hi]. The maximum
// storage per reaction is maxrows + 1 intervals, plus the null slot at 0.
struct Node {
    double lo, hi;
    Id child[2], priority, best;
    double width() const { return hi - lo; }
};

// A fixed permutation of insertion indices balances the tree. It never uses
// the sampler's random stream or affects the ordering of equal-width gaps.
Id priority(Id k) {
    k ^= k >> 16;
    k *= 0x7feb352dU;
    k ^= k >> 15;
    k *= 0x846ca68bU;
    return k ^ (k >> 16);
}

struct Column {
    Node* nodes;
    double low, high, left, width;
    Id root, used, salt;

    void refresh(Id id) {
        Node& n = nodes[id];
        Id best = id;
        // The entire left subtree precedes this node, then the right subtree.
        // For equal rounded widths, NumPy argmax keeps the first interval.
        if (n.child[0]) {
            const Id l = nodes[n.child[0]].best;
            if (nodes[l].width() >= n.width()) best = l;
        }
        if (n.child[1]) {
            const Id r = nodes[n.child[1]].best;
            if (nodes[r].width() > nodes[best].width()) best = r;
        }
        n.best = best;
    }

    // Return the new subtree root, or zero to signal a duplicate (no change).
    Id insert(Id id, double x, double upper) {
        if (!id) {
            const Id fresh = ++used;
            nodes[fresh] = {x, upper, {0, 0}, priority(fresh + salt), fresh};
            return fresh;
        }
        Node& n = nodes[id];
        if (x == n.lo || x == n.hi) return 0;
        const bool right = x > n.lo;
        if (right && x < n.hi) {
            // Split [lo, hi] into [lo, x] here and insert [x, hi] before
            // every existing interval in the right subtree.
            upper = n.hi;
            n.hi = x;
        }
        const Id next = insert(n.child[right], x, upper);
        if (!next) return 0;
        Node& child = nodes[next];
        if (child.priority > n.priority) {
            // Rotate to restore the treap's heap order without changing
            // the left-to-right sequence of intervals.
            n.child[right] = child.child[!right];
            child.child[!right] = id;
            refresh(id);
            refresh(next);
            return next;
        }
        n.child[right] = next;
        refresh(id);
        return id;
    }

    void add(double x) {
        if (x == low || x == high) return;
        const Id next = insert(root, x, high);
        if (!next) return;
        root = next;
        const Node& best = nodes[nodes[root].best];
        left = best.lo;
        width = best.width();
    }
};

struct Index {
    int count, capacity, threads, rows;
    std::vector<Column> columns;
    std::unique_ptr<Node[]> arena;

    Index(int n, int cap, int workers, const double* low, const double* high)
        : count(n), capacity(cap), threads(std::min(n, workers)), rows(0),
          columns(n), arena(new Node[(std::size_t(cap) + 2) * n]) {
        // Leave unused arena slots uninitialized. Only distinct interior
        // observations require new nodes. No allocation occurs during add.
        for (int j = 0; j < n; ++j) {
            Node* base = arena.get() + (std::size_t(cap) + 2) * j;
            const Id salt = Id(j) * 0x9e3779b9U;
            base[1] = {low[j], high[j], {0, 0}, priority(1 + salt), 1};
            columns[j] = {base, low[j], high[j], low[j], base[1].width(), 1, 1, salt};
        }
    }
};
} // namespace

extern "C" void* gaps_new(int cols, int maxrows, int threads,
                          const double* low, const double* high) {
    if (cols <= 0 || maxrows < 0 || threads <= 0 || !low || !high) return nullptr;
    if (std::size_t(cols) > std::numeric_limits<std::size_t>::max() /
                              sizeof(Node) / (std::size_t(maxrows) + 2)) return nullptr;
    for (int j = 0; j < cols; ++j) {
        if (!(low[j] < high[j]) || !std::isfinite(high[j] - low[j])) return nullptr;
    }
    try {
        return new Index(cols, maxrows, threads, low, high);
    } catch (...) {
        return nullptr;
    }
}

extern "C" int gaps_add(void* index, const double* row) {
    Index* p = static_cast<Index*>(index);
    if (!p || !row) return 1;
    if (p->rows == p->capacity) return 2;
    // Reject the whole row before making any change.
    for (int j = 0; j < p->count; ++j) {
        const Column& col = p->columns[j];
        if (!(col.low <= row[j] && row[j] <= col.high)) return 3;
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(p->threads) if(p->threads > 1)
#endif
    for (int j = 0; j < p->count; ++j) p->columns[j].add(row[j]);
    ++p->rows;
    return 0;
}

extern "C" int gaps_read(void* index, double* left, double* width) {
    const Index* p = static_cast<const Index*>(index);
    if (!p || !left || !width) return 1;
    for (int j = 0; j < p->count; ++j) {
        left[j] = p->columns[j].left;
        width[j] = p->columns[j].width;
    }
    return 0;
}

extern "C" void gaps_free(void* index) {
    delete static_cast<Index*>(index);
}
