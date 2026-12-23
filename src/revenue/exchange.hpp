#pragma once
#include "kernel.hpp"
using LD = long double;
struct Best {
    Pair ij{-1, -1};
    LD gain = -1e30L, second = -1e30L;
    void push(int i, int j, LD value) {
        if (value > gain || (value == gain && Pair(i, j) < ij)) {
            second = gain;
            gain = value;
            ij = {i, j};
        } else
            second = std::max(second, value);
    }
};
struct Stats {
    Best best;
    std::vector<Pair> contenders;
    int structural = 0, pruned = 0, extra = 0, withMixed = 0, extraNear = 0;
    long long witnesses = 0, computed = 0;
    double gradientMs = 0;
};
// A gradient is identically zero if its own exposure is zero and all
// outgoing customers are selected. On an isolated equal reciprocal edge
// {i,j}, the derivative at i is sqrt(w)*(1-2*z[j]). Both tests are exact.
inline std::vector<int> zeroGradients(const Graph &G, const V &z) {
    std::vector<int> zero(G.n, 1), out(G.n);
    for (int h = 0; h < G.n; ++h)
        for (auto e : G.in[h]) {
            ++out[e.u];
            if (z[e.u] != 0)
                zero[h] = 0;
            if (z[h] != 1)
                zero[e.u] = 0;
        }
    for (int i = 0; i < G.n; ++i)
        if (out[i] == 1 && G.in[i].size() == 1) {
            auto [j, w] = G.in[i][0];
            if (z[j] == .5 && out[j] == 1 && G.in[j].size() == 1 && G.in[j][0].u == i &&
                G.in[j][0].w == w)
                zero[i] = 1;
        }
    return zero;
}
struct Exchange {
    struct Hit {
        int row, left, right, next;
    };
    const Kernel &K;
    const Graph &G;
    int n, q;
    LD guard;
    // Cache the gradient summands for the current point only.
    V excluded, pre, suf, cash;
    L B, g;
    std::vector<std::vector<int>> off;
    std::vector<std::vector<Pair>> inActive;
    std::vector<std::vector<std::pair<int, LD>>> direct;
    std::vector<int> head, keys, stamp;
    std::vector<Hit> links;
    L dir, cap;
    std::vector<int> A, J, zero;
    explicit Exchange(const Kernel &k)
        : K(k), G(k.G), n(G.n), q(k.q), excluded(K.b.size()), suf(q), cash(q), B(G.m), g(n), off(n),
          inActive(n), direct(n), head(n), stamp(n), dir(n), cap(n) {
        size_t md = 0;
        for (auto &row : G.in)
            md = std::max(md, row.size());
        pre.resize((md + 1) * q);
        // Screen only pairs whose upper bounds remain below the best gain after rounding.
        guard = G.B * (4 * K.bound + 64 * (n + q + 32) * std::numeric_limits<double>::epsilon());
    }
    int edge(int h, int a) const { return int(K.offset[h] / q) + a; }
    void prepare(const V &z, bool rev) {
        A.clear();
        J.clear();
        std::fill(g.begin(), g.end(), 0);
        for (int i = 0; i < n; ++i) {
            (z[i] == .5 ? A : J).push_back(i);
            inActive[i].clear();
            off[i].clear();
            direct[i].clear();
        }
        for (int h = 0; h < n; ++h) {
            const auto &row = G.in[h];
            int d = row.size();
            if (!d)
                continue;
            std::fill_n(pre.data(), q, 1.);
            std::fill(cash.begin(), cash.end(), 0.);
            for (int l = 0; l < d; ++l) {
                int j = row[l].u;
                auto b = K.edge(h, l);
                auto p = pre.data() + l * q;
                if (z[j] == .5)
                    inActive[j].emplace_back(h, l);
                else
                    off[h].push_back(l);
#pragma omp simd
                for (int t = 0; t < q; ++t) {
                    double a = z[j] * b[t];
                    cash[t] += p[t] * a;
                    p[q + t] = p[t] * (1 - a);
                }
            }
            LD revenue = 0;
            for (int t = 0; t < q; ++t)
                revenue += K.weight[t] * cash[t];
            g[h] -= revenue;
            std::fill(suf.begin(), suf.end(), 1.);
            for (int l = d - 1; l >= 0; --l) {
                int j = row[l].u;
                auto b = K.edge(h, l);
                auto p = pre.data() + l * q;
                const int e = edge(h, l);
                auto cur = excluded.data() + size_t(e) * q;
#pragma omp simd
                for (int t = 0; t < q; ++t) {
                    cur[t] = K.weight[t] * b[t] * p[t] * suf[t];
                    suf[t] *= 1 - z[j] * b[t];
                }
                LD a = 0;
                for (int t = 0; t < q; ++t)
                    a += cur[t];
                B[e] = a;
                g[j] += (1 - z[h]) * a;
                if (z[j] != z[h]) {
                    if (z[j] == .5)
                        direct[j].emplace_back(h, a);
                    else
                        direct[h].emplace_back(j, a);
                }
            }
        }
        zero = zeroGradients(G, z);
        for (int i = 0; i < n; ++i)
            if (zero[i])
                g[i] = 0;
            else if (rev)
                g[i] = -g[i];
    }
    void touch(int i, int j) {
        if (stamp[j] != i) {
            stamp[j] = i;
            dir[j] = cap[j] = 0;
            head[j] = -1;
            keys.push_back(j);
        }
    }
    // Full correction on a surviving pair. The active factor is >=1/2.
    LD correction(int j, const V &z, Stats &stats) const {
        LD value = dir[j];
        if (head[j] != -1)
            ++stats.withMixed;
        for (int h = head[j]; h != -1; h = links[h].next) {
            const auto &w = links[h];
            auto b = K.edge(w.row, w.left);
            auto term = excluded.data() + size_t(edge(w.row, w.right)) * q;
            double a = 0;
            for (int t = 0; t < q; ++t)
                a += term[t] * (b[t] / (1 - .5 * b[t]));
            value += (1 - z[w.row]) * a;
            ++stats.computed;
        }
        return value;
    }
    Stats scan(const V &z, bool rev) {
        Stats stats;
        auto start = Clock::now();
        prepare(z, rev);
        stats.gradientMs = secs(start) * 1000;
        if (A.empty() || J.empty())
            return stats;
        int first =
            *std::min_element(A.begin(), A.end(), [&](int i, int j) { return g[i] < g[j]; });
        int target =
            *std::max_element(J.begin(), J.end(), [&](int i, int j) { return g[i] < g[j]; });
        std::iter_swap(A.begin(), std::find(A.begin(), A.end(), first));
        std::fill(stamp.begin(), stamp.end(), -1);
        for (int i : A) {
            keys.clear();
            links.clear();
            for (auto [j, value] : direct[i]) {
                touch(i, j);
                dir[j] += value;
            }
            for (auto [v, a] : inActive[i]) {
                LD left = B[edge(v, a)];
                for (int l : off[v]) {
                    int j = G.in[v][l].u;
                    touch(i, j);
                    if (z[v] == 1)
                        continue;
                    LD right = 2 * B[edge(v, l)];
                    cap[j] += (1 - z[v]) * (rev ? right : std::min(left, right));
                    links.push_back({v, a, l, head[j]});
                    head[j] = int(links.size()) - 1;
                }
            }
            stats.structural += keys.size();
            stats.witnesses += links.size();
            if (i == first) {
                if (stamp[target] != i) {
                    stats.best.push(first, target, (g[target] - g[first]) / 2);
                    stats.contenders.emplace_back(first, target);
                    ++stats.extra;
                } else
                    std::iter_swap(keys.begin(), std::find(keys.begin(), keys.end(), target));
            }
            for (int j : keys) {
                LD value = (g[j] - g[i]) / 2;
                LD upper = value + (dir[j] + cap[j]) / 4;
                const bool prune = upper + guard < stats.best.gain - guard;
                if (prune)
                    ++stats.pruned;
                else {
                    value += correction(j, z, stats) / 4;
                    stats.best.push(i, j, value);
                    if (value + 2 * guard >= stats.best.gain)
                        stats.contenders.emplace_back(i, j);
                }
            }
        }
        // When several base scores cannot be distinguished, account for
        // near competitors outside the structural support too. A guard is
        // never used as the acceptance threshold.
        LD base = (g[target] - g[first]) / 2;
        if (base + 2 * guard >= stats.best.gain) {
            for (int i : A)
                if (g[i] <= g[first] + 4 * guard)
                    for (int j : J)
                        if ((i != first || j != target) &&
                            (g[j] - g[i]) / 2 + 2 * guard >= stats.best.gain) {
                            stats.contenders.emplace_back(i, j);
                            ++stats.extraNear;
                        }
        }
        return stats;
    }
};
