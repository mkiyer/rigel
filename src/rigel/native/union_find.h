// Disjoint sets shared by the locus builder and the MAP curvature blocks.
#pragma once

#include <cstdint>
#include <numeric>
#include <utility>
#include <vector>

namespace rigel {

// Disjoint-set forest with path halving and union by rank.
struct UnionFind {
    std::vector<int32_t> parent;
    std::vector<int32_t> rank;

    explicit UnionFind(int32_t n) : parent(n), rank(n, 0) { std::iota(parent.begin(), parent.end(), 0); }

    int32_t find(int32_t x) {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    }

    void unite(int32_t a, int32_t b) {
        a = find(a);
        b = find(b);
        if (a == b) return;
        if (rank[a] < rank[b]) std::swap(a, b);
        parent[b] = a;
        if (rank[a] == rank[b]) ++rank[a];
    }
};

}  // namespace rigel
