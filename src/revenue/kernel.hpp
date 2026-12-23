#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
#include <quadmath.h>
using V = std::vector<double>;
using L = std::vector<long double>;
using Q = __float128;
using Pair = std::pair<int, int>;
using Clock = std::chrono::steady_clock;
inline double secs(Clock::time_point a) {
    return std::chrono::duration<double>(Clock::now() - a).count();
}
inline void need(bool ok, const std::string &msg) {
    if (!ok)
        throw std::runtime_error(msg);
}
struct Arc {
    int u;
    double w;
};
struct Graph {
    int n, m = 0;
    std::vector<std::vector<Arc>> in;
    long double dmax = 0, wmin = 1, B = 0;
    explicit Graph(int nodes) : n(nodes), in(n) {}
    void add(int u, int i, double w) {
        if (w == 0)
            return;
        need(i != u && w > 0 && w <= 1, "bad arc");
        in[i].push_back({u, w});
        ++m;
    }
    void finish() {
        for (auto &r : in) {
            std::sort(r.begin(), r.end(), [](Arc a, Arc b) { return a.u < b.u; });
            long double d = 0;
            for (auto a : r) {
                d += a.w;
                wmin = std::min(wmin, (long double)a.w);
            }
            dmax = std::max(dmax, d);
            B += sqrtl(d);
        }
    }
};
struct Result {
    long double f = 0;
    L g;
};
struct Kernel {
    const Graph &G;
    int low = 0, high = 0, q;
    V t, weight, b;
    std::vector<size_t> offset;
    long double bound;
    explicit Kernel(const Graph &g) : G(g) {
        constexpr long double h = .25L;
        const long double pi = acosl(-1.L), c = h / (2 * sqrtl(pi)), r = expl(-h / 2);
        while (expl((low - 1) * h) * G.dmax > 1e-7L)
            --low;
        while (expl((high + 1) * h) * G.wmin < 44)
            ++high;
        long double left = expl((low - 1) * h), right = expl((high + 1) * h);
        long double m1 = c * sqrtl(left) / (1 - r), m2 = c * powl(left, 1.5L) / (1 - r * r * r);
        t.push_back(m2 / m1);
        weight.push_back(m1 * m1 / m2);
        for (int a = low; a <= high; ++a) {
            t.push_back(expl(a * h));
            weight.push_back(c * expl(-a * h / 2));
        }
        t.push_back(right);
        weight.push_back(c / (sqrtl(right) * (1 - r)));
        long double v = expl(-pi * pi / h);
        bound = sqrtl(2) * h / (2 * pi) * v / (1 - v) +
                c * powl(G.dmax * left, 2.5L) / (6 * (1 - powl(r, 5))) +
                c * expl(-right * G.wmin) / ((1 - r) * sqrtl(right * G.wmin));
        need(bound < 1e-18L, "quadrature truncation bound");
        q = t.size();
        b.reserve(size_t(q) * G.m);
        for (const auto &row : G.in) {
            offset.push_back(b.size());
            for (auto e : row)
                for (double s : t)
                    b.push_back(-std::expm1(-s * e.w));
        }
    }
    const double *edge(int i, int j) const { return b.data() + offset[i] + size_t(j) * q; }
};

// One allocation per workspace. All Q-lanes are independent until the
// long-double reductions. Never subtract rounded P(u) and P(v).
struct Frontiers {
    const Kernel &K;
    int n, q, rows = 0;
    V pv, pr, sv, sr, cash, tmp1, tmp2;
    L a, s;
    explicit Frontiers(const Kernel &k)
        : K(k), n(k.G.n), q(k.q), sv(q), sr(q), cash(q), tmp1(q), tmp2(q), a(n), s(n) {
        for (const auto &r : K.G.in)
            rows = std::max(rows, int(r.size()));
        pv.resize(size_t(rows + 1) * q);
        pr.resize(pv.size());
    }
    size_t bytes() const { return 8 * (2 * pv.size() + 5 * q) + 2 * n * sizeof(long double); }
    // u<=v, v-u=gap*1. Sign flip and frontier reversal for H(x)=F(1-x).
    void run(const V &u, const V &v, double gap, bool rev) {
        std::fill(a.begin(), a.end(), 0);
        std::fill(s.begin(), s.end(), 0);
        const V &z = rev ? v : u;
        for (int i = 0; i < n; ++i) {
            const auto &row = K.G.in[i];
            int d = row.size();
            if (!d)
                continue;
            std::fill_n(pv.data(), q, 1.);
            std::fill_n(pr.data(), q, 0.);
            std::fill(cash.begin(), cash.end(), 0.);
            for (int l = 0; l < d; ++l) {
                auto p = pv.data() + l * q, r = pr.data() + l * q;
                const double *b = K.edge(i, l);
                int j = row[l].u;
                const double scale = rev ? 0. : gap;
#pragma omp simd
                for (int h = 0; h < q; ++h) {
                    cash[h] += (p[h] + scale * r[h]) * (z[j] * b[h]);
                    p[h + q] = p[h] * (1 - v[j] * b[h]);
                    r[h + q] = r[h] * (1 - u[j] * b[h]) + p[h] * b[h];
                }
            }
            long double self = 0, width = 0;
            for (int h = 0; h < q; ++h) {
                self += cash[h] * K.weight[h];
                width += pr[d * q + h] * K.weight[h];
            }
            a[i] -= self;
            s[i] += width;
            std::fill(sv.begin(), sv.end(), 1.);
            std::fill(sr.begin(), sr.end(), 0.);
            for (int l = d - 1; l >= 0; --l) {
                auto p = pv.data() + l * q, r = pr.data() + l * q;
                const double *b = K.edge(i, l);
                int j = row[l].u;
                const double scale = rev ? 0. : gap;
#pragma omp simd
                for (int h = 0; h < q; ++h) {
                    const double ex = p[h] * sv[h];
                    const double delta = r[h] * (sv[h] + gap * sr[h]) + p[h] * sr[h];
                    const double w = K.weight[h] * b[h];
                    tmp1[h] = w * (ex + scale * delta);
                    tmp2[h] = w * (ex + (1 - u[i]) * delta);
                    sr[h] = sr[h] * (1 - u[j] * b[h]) + sv[h] * b[h];
                    sv[h] *= 1 - v[j] * b[h];
                }
                long double gain = 0, spread = 0;
                for (int h = 0; h < q; ++h) {
                    gain += tmp1[h];
                    spread += tmp2[h];
                }
                a[j] += (1 - z[i]) * gain;
                s[j] += spread;
            }
        }
        for (int i = 0; i < n; ++i) {
            if (rev)
                a[i] = -a[i];
            s[i] *= gap;
        }
    }
};
