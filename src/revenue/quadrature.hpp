#pragma once
#include "kernel.hpp"
namespace fine {
// Independent binary128 reference: a half-step shifted, finer, *uncompressed*
// log grid. Expand the left tail analytically through order two using
// E[Z], E[Z^2]. The right tail uses P(Z>0). Use only reconstructed inputs.
struct Ref {
    Q f = 0;
    std::vector<Q> g, h;
};
template <class Point>
Ref high(const Graph &G, const Point &x, const std::vector<Pair> &pairs = {}) {
    Set wanted(G.n, pairs.empty());
    for (auto [i, j] : pairs)
        wanted[i] = wanted[j] = 1;
    const Q h = Q(5) / 32, c = h / (2 * sqrtq(acosq(-1)));
    int l = 0, u = 0;
    auto node = [&](int k) { return expq((k + Q(.5)) * h); };
    while (node(l - 1) * G.dmax > Q(1e-12))
        --l;
    while (node(u + 1) * G.wmin < 70)
        ++u;
    const Q m1 = c * sqrtq(node(l - 1)) / (1 - expq(-h / 2));
    const Q m2 = c * node(l - 1) * sqrtq(node(l - 1)) / (1 - expq(-3 * h / 2));
    const Q highTail = c / sqrtq(node(u + 1)) / (1 - expq(-h / 2));
    std::vector<Q> ts, ms;
    for (int k = l; k <= u; ++k) {
        ts.push_back(node(k));
        ms.push_back(c / sqrtq(node(k)));
    }
    ts.push_back(0);
    ms.push_back(highTail);
    Ref ret;
    ret.g.resize(G.n);
    ret.h.resize(pairs.size());
    std::vector<int> pos(G.n, -1);
    for (int i = 0; i < G.n; ++i) {
        check_clock();
        if (!wanted[i] &&
            std::none_of(G.in[i].begin(), G.in[i].end(), [&](auto e) { return wanted[e.u] != 0; }))
            continue;
        const auto &row = G.in[i];
        const int d = int(row.size());
        if (!d)
            continue;
        std::vector<Q> b(d), term(d), prefix(d + 1), suff(d + 1), db(d), mixed;
        Q mean = 0, var = 0;
        for (int a = 0; a < d; ++a) {
            auto [j, w] = row[a];
            pos[j] = a;
            Q p = x[j];
            mean += p * w;
            var += p * (1 - p) * Q(w) * w;
        }
        Q A = m1 * mean - m2 * (mean * mean + var) / 2;
        for (int a = 0; a < d; ++a) {
            auto [j, w] = row[a];
            db[a] = Q(w) * (m1 - m2 * (mean + (Q(.5) - x[j]) * w));
        }
        // Only co-receiver terms need a double exclusion. Each sampled pair
        // has an active endpoint at 1/2. Divide out only that safe factor.
        std::vector<std::array<int, 3>> work;
        for (int hidx = 0; hidx < int(pairs.size()); ++hidx) {
            auto [a, bj] = pairs[hidx];
            int p = pos[a], r = pos[bj];
            if (p >= 0 && r >= 0 && x[i] != 1) {
                work.push_back({p, r, hidx});
                mixed.push_back(m2 * Q(row[p].w) * row[r].w);
            }
        }
        for (size_t q = 0; q < ts.size(); ++q) {
            if (q % 16 == 0)
                check_clock();
            prefix[0] = suff[d] = 1;
            for (int a = 0; a < d; ++a) {
                Q t = ts[q] * row[a].w, p = x[row[a].u];
                b[a] = (ts[q] == 0 || t > 89) ? Q(1) : -expm1q(-t);
                term[a] = 1 - p * b[a];
                prefix[a + 1] = prefix[a] * term[a];
            }
            A += ms[q] * (1 - prefix[d]);
            for (int a = d - 1; a >= 0; --a) {
                suff[a] = suff[a + 1] * term[a];
                db[a] += ms[q] * b[a] * prefix[a] * suff[a + 1];
            }
            for (size_t r = 0; r < work.size(); ++r) {
                auto [a, j, k] = work[r];
                mixed[r] += ms[q] * b[a] * b[j] * prefix[j] * suff[j + 1] / term[a];
            }
        }
        ret.f += (1 - Q(x[i])) * A;
        ret.g[i] -= A;
        for (int a = 0; a < d; ++a)
            ret.g[row[a].u] += (1 - Q(x[i])) * db[a];
        for (size_t r = 0; r < work.size(); ++r)
            ret.h[work[r][2]] -= (1 - Q(x[i])) * mixed[r];
        for (size_t r = 0; r < pairs.size(); ++r) {
            auto [a, v] = pairs[r];
            if (i == a && pos[v] >= 0)
                ret.h[r] -= db[pos[v]];
            if (i == v && pos[a] >= 0)
                ret.h[r] -= db[pos[a]];
        }
        for (auto a : row)
            pos[a.u] = -1;
    }
    return ret;
}
} // namespace fine
