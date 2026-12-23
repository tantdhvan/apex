#pragma once
#include <cstring>
#include "exchange.hpp"
#include "quadrature.hpp"
using W = std::vector<Q>;
template <class T> T sum(const std::vector<T> &a) {
    return std::accumulate(a.begin(), a.end(), T(0));
}
template <class T> T ab(T x) {
    return x < 0 ? -x : x;
}
// A single static equality-constrained BFNS rate. Handle tied jumps in index
// order and interpolate rates between breakpoints to avoid rounding lambda.
template <class T>
std::vector<T> rates(const std::vector<T> &upper, const std::vector<T> &span, int r) {
    int n = upper.size();
    std::vector<T> lo(n), events;
    for (int i = 0; i < n; ++i) {
        need(span[i] >= 0, "negative spread");
        lo[i] = upper[i] - span[i];
        events.push_back(lo[i]);
        events.push_back(upper[i]);
    }
    std::sort(events.begin(), events.end());
    auto rate = [&](int i, T x, bool inclusive) {
        if (upper[i] == lo[i])
            return T(x < upper[i] || (inclusive && x == upper[i]));
        if (x <= lo[i])
            return T(1);
        if (x >= upper[i])
            return T(0);
        return (upper[i] - x) / span[i];
    };
    auto mass = [&](T x, bool inc) {
        T v = 0;
        for (int i = 0; i < n; ++i)
            v += rate(i, x, inc);
        return v;
    };
    int a = 0, b = 2 * n - 1;
    while (a < b) {
        int k = (a + b) / 2;
        if (mass(events[k], false) > r)
            a = k + 1;
        else
            b = k;
    }
    std::vector<T> z(n);
    T t = events[a], before = mass(t, true);
    if (before >= r) {
        T left = r - mass(t, false);
        for (int i = 0; i < n; ++i) {
            z[i] = rate(i, t, false);
            if (upper[i] == lo[i] && upper[i] == t && left > 0) {
                z[i] = std::min(T(1), left);
                left -= z[i];
            }
        }
    } else {
        need(a > 0, "quota bracket");
        T prev = events[a - 1], start = mass(prev, false);
        T l = (start - r) / (start - before);
        for (int i = 0; i < n; ++i)
            z[i] = (1 - l) * rate(i, prev, false) + l * rate(i, t, true);
    }
    for (T u : z)
        need(u >= 0 && u <= 1, "unit box");
    need(ab(sum(z) - r) < T(1e-9), "quota residual");
    return z;
}
// Static Feldman max-min direction, no time loop or rounding.
template <class T> struct LP {
    std::vector<T> a, b;
    T first, offset;
    LP(const V &x, const V &y, std::vector<T> g, std::vector<T> h, T f, T r)
        : a(g), b(h), first(f) {
        for (size_t j = 0; j < a.size(); ++j) {
            a[j] *= 1 - T(x[j]);
            b[j] *= -T(y[j]);
        }
        offset = r + sum(b);
    }
    template <class Z> std::pair<T, T> objective(const std::vector<Z> &z) const {
        T u = first, v = offset;
        for (size_t j = 0; j < z.size(); ++j) {
            u += z[j] * a[j];
            v -= z[j] * b[j];
        }
        return {u, v};
    }
    std::vector<T> solve(int r, int iterations, T &dual) const {
        auto expose = [&](T t) {
            std::vector<int> idx(a.size());
            std::iota(idx.begin(), idx.end(), 0);
            std::vector<T> scores(a.size()), z(a.size());
            for (size_t i = 0; i < a.size(); ++i)
                scores[i] = t * a[i] - (1 - t) * b[i];
            std::partial_sort(idx.begin(), idx.begin() + r, idx.end(), [&](int i, int j) {
                return scores[i] == scores[j] ? i < j : scores[i] > scores[j];
            });
            for (int j = 0; j < r; ++j)
                z[idx[j]] = 1;
            auto uv = objective(z);
            dual = std::min(dual, t * uv.first + (1 - t) * uv.second);
            return z;
        };
        auto gap = [&](const std::vector<T> &z) {
            auto uv = objective(z);
            return uv.first - uv.second;
        };
        dual = T(1e25);
        auto left = expose(0), right = expose(1);
        if (gap(left) >= 0)
            return left;
        if (gap(right) <= 0)
            return right;
        T lo = 0, hi = 1;
        for (int j = 0; j < iterations; ++j) {
            T mid = (lo + hi) / 2;
            auto z = expose(mid);
            if (gap(z) < 0) {
                lo = mid;
                left = std::move(z);
            } else {
                hi = mid;
                right = std::move(z);
            }
        }
        T t = -gap(left) / (gap(right) - gap(left));
        for (size_t i = 0; i < a.size(); ++i)
            left[i] += t * (right[i] - left[i]);
        return left;
    }
};

// Each continuous component receives its own paid, in-memory reconstruction.
// No file of recovered coefficients is read by any solver.
struct RevenueExtension {
    Oracle &o;
    Graph graph;
    Kernel kernel;
    static Graph build(Oracle &o) {
        Graph g(o.n);
        for (auto [u, v, w] : o.recover())
            g.add(u, v, w);
        g.finish();
        require(g.m > 0, "empty recovered network");
        // Fingerprint the reconstructed arc list in its canonical order.
        uint64_t hash = 14695981039346656037ULL;
        for (int i = 0; i < g.n; ++i)
            for (auto a : g.in[i]) {
                uint64_t bits;
                std::memcpy(&bits, &a.w, sizeof(bits));
                for (auto word : {uint64_t(i), uint64_t(a.u), bits})
                    hash = (hash ^ word) * 1099511628211ULL;
            }
        o.progress.digest = hash;
        return g;
    }
    explicit RevenueExtension(Oracle &oracle) : o(oracle), graph(build(o)), kernel(graph) {
        check_clock();
    }
    RevenueExtension(const RevenueExtension &) = delete;
};

inline V oriented(const V &x, bool rev) {
    V z = x;
    if (rev)
        for (auto &p : z)
            p = 1 - p;
    return z;
}

inline Pair best_exchange(const RevenueExtension &f, Exchange &e, const V &x) {
    check_clock();
    auto &o = f.o;
    V z = oriented(x, o.reverse);
    auto s = e.scan(z, o.reverse);
    ++o.gradients;
    ++o.interactions;
    check_clock();
    if (s.best.ij.first < 0)
        return {-1, -1};
    Q best = s.best.gain;
    Pair winner = s.best.ij;
    if (s.extraNear || s.best.gain - s.best.second <= 2 * e.guard || ab(s.best.gain) <= e.guard) {
        ++o.progress.refined;
        auto &pairs = s.contenders;
        std::sort(pairs.begin(), pairs.end());
        pairs.erase(std::unique(pairs.begin(), pairs.end()), pairs.end());
        require(!pairs.empty(), "missing contender");
        auto precise = fine::high(f.graph, z, pairs);
        best = -1e30;
        for (size_t k = 0; k < pairs.size(); ++k) {
            auto [i, j] = pairs[k];
            Q a = e.zero[i] ? Q(0) : precise.g[i], b = e.zero[j] ? Q(0) : precise.g[j];
            Q delta = (o.reverse ? -1 : 1) * (b - a) / 2 - precise.h[k] / 4;
            // Moving the half from one endpoint of an isolated reciprocal
            // edge to the other leaves its revenue invariant.
            const auto &in = f.graph.in;
            if (!o.directed && in[i].size() == 1 && in[j].size() == 1 && in[i][0].u == j)
                delta = 0;
            if (delta > best) {
                best = delta;
                winner = pairs[k];
            }
        }
    }
    return best > 0 ? winner : Pair{-1, -1};
}

inline Set exact_local(const RevenueExtension &f, int r, Random &rng) {
    f.o.progress.phase = "vondrak";
    V x(f.graph.n);
    std::fill_n(x.begin(), 2 * r, .5);
    Exchange e(f.kernel);
    for (;;) {
        auto [i, j] = best_exchange(f, e, x);
        if (i < 0)
            return pipage(x, r, rng);
        require(x[i] == .5 && x[j] == 0, "invalid half-grid move");
        x[i] = 0;
        x[j] = .5;
        ++f.o.progress.moves;
    }
}

// APEX and Augmented AD/BFNS retain their sampled estimators. They only
// share the quota solver, never a continuous baseline's recovered graph.
inline Vec revenue_rates(const Vec &upper, const Vec &lower, int r) {
    L a(upper.begin(), upper.end()), s(a.size());
    for (size_t i = 0; i < a.size(); ++i)
        s[i] = a[i] - lower[i];
    auto p = rates(a, s, r);
    return Vec(p.begin(), p.end());
}

namespace bf {
struct Test {
    bool flag;
    long double lambda, slack, uncertainty;
};
Test assess(const L &a, const L &s, const L &p) {
    long double low = -1e30L, high = 1e30L;
    for (size_t i = 0; i < p.size(); ++i) {
        long double t = a[i] - s[i] * p[i];
        if (p[i] < 1)
            low = std::max(low, t);
        if (p[i] > 0)
            high = std::min(high, t);
    }
    long double lambda = (low + high) / 2;
    long double eps = 1e-13L + std::max(0.L, (low - high) / 2), worst = 0;
    for (size_t i = 0; i < p.size(); ++i) {
        if ((p[i] == 1 && a[i] - s[i] > lambda + 2 * eps) || (p[i] == 0 && a[i] < lambda - 2 * eps))
            continue;
        worst = std::max(worst, s[i] > 0 ? std::min(1.L, 2 * eps / s[i]) : 1.L);
    }
    return {worst >= 1e-9L, lambda, high - low, worst};
}

struct InvalidStage {};
struct RightHandSide {
    const RevenueExtension &f;
    int r;
    Frontiers fused;
    Set isolated;
    RightHandSide(const RevenueExtension &ext, int rank)
        : f(ext), r(rank), fused(f.kernel), isolated(f.graph.n, 1) {
        for (int i = 0; i < f.graph.n; ++i)
            for (auto e : f.graph.in[i])
                isolated[i] = isolated[e.u] = 0;
    }
    void operator()(const Vec &x, Vec &p, double t) {
        check_clock();
        auto &o = f.o;
        int n = o.n;
        double d = 1 - t;
        require(d > 0 && d <= 1, "invalid BFNS time");
        Vec u(n), v(n);
        for (int i = 0; i < n; ++i) {
            require(std::isfinite(x[i]), "nonfinite BFNS stage");
            if (x[i] < -1e-12 || x[i] > t + 1e-12)
                throw InvalidStage{};
            double a = std::clamp(x[i], 0., t);
            u[i] = o.reverse ? t - a : a;
            v[i] = u[i] + d;
        }
        ++o.progress.rhs;
        o.gradients += 2;
        fused.run(u, v, d, o.reverse);
        bool refine = false;
        for (int i = 0; i < n; ++i) {
            if (isolated[i]) {
                fused.a[i] = fused.s[i] = 0;
                continue;
            }
            if (!(fused.s[i] > 0) || fused.a[i] - fused.s[i] == fused.a[i])
                refine = true;
        }
        if (!refine) {
            auto z = rates(fused.a, fused.s, r);
            refine = assess(fused.a, fused.s, z).flag;
            if (!refine)
                p.assign(z.begin(), z.end());
        }
        if (refine) {
            ++o.progress.fallback;
            W lo(n), hi(n), a(n), s(n);
            for (int i = 0; i < n; ++i) {
                Q b = std::clamp(x[i], 0., t);
                lo[i] = o.reverse ? Q(t) - b : b;
                hi[i] = lo[i] + (1 - Q(t));
            }
            auto lower = fine::high(f.graph, lo), upper = fine::high(f.graph, hi);
            for (int i = 0; i < n; ++i)
                if (!isolated[i]) {
                    a[i] = o.reverse ? -upper.g[i] : lower.g[i];
                    s[i] = lower.g[i] - upper.g[i];
                    require(s[i] > 0 && a[i] - s[i] != a[i], "unresolved BFNS width");
                }
            auto z = rates(a, s, r);
            p.assign(z.begin(), z.end());
        }
        require(ab(std::accumulate(p.begin(), p.end(), 0.L) - r) < 1e-9L, "BFNS mass");
        check_clock();
    }
};
} // namespace bf

inline Vec flow_endpoint(const RevenueExtension &f, int r, double tol) {
    namespace ode = boost::numeric::odeint;
    f.o.progress.phase = "bfns";
    Vec x(f.graph.n);
    bf::RightHandSide rhs(f, r);
    auto stepper = ode::make_controlled(tol, tol, ode::runge_kutta_dopri5<Vec>());
    double end = 1 - tol;
    // DOPRI stages can leave the unit cube even if both endpoints are
    // feasible. Discard such trials, including the cached last derivative.
    double t = 0, dt = .01;
    while (t < end) {
        check_clock();
        dt = std::min(dt, end - t);
        require(t + dt > t, "BFNS step underflow");
        try {
            auto result = stepper.try_step(std::ref(rhs), x, t, dt);
            if (result == ode::success)
                ++f.o.progress.accepted;
            else
                ++f.o.progress.rejected;
        } catch (const bf::InvalidStage &) {
            ++f.o.progress.invalid;
            stepper.reset();
            dt *= .5;
        }
    }
    Vec tail;
    rhs(x, tail, end);
    for (int i = 0; i < f.graph.n; ++i)
        x[i] += (1 - end) * tail[i];
    require(std::abs(mass(x) - r) < 1e-7, "continuous endpoint mass");
    for (double z : x)
        require(z >= -1e-12 && z <= 1 + 1e-12, "invalid BFNS endpoint");
    return x;
}
inline Set exact_flow(const RevenueExtension &f, int r, Random &rng) {
    return pipage(flow_endpoint(f, r, 1e-9), r, rng);
}

// Keep the small coordinate u=x or u=1-y separately. When the requested
// argument is 1-u, evaluate each complement factor as (1-b)+u*b and
// use u directly for the customer's nonselection probability.
inline Result feldman_eval(const RevenueExtension &f, const L &u, bool upper) {
    const Kernel &k = f.kernel;
    const auto &G = f.graph;
    bool flip = upper != f.o.reverse;
    int q = k.q;
    Result z;
    z.g.resize(G.n);
    L pre, suf(q), cash(q);
    for (int i = 0; i < G.n; ++i) {
        check_clock();
        const auto &row = G.in[i];
        int d = row.size();
        if (!d)
            continue;
        pre.resize(size_t(d + 1) * q);
        std::fill_n(pre.begin(), q, 1.L);
        std::fill(cash.begin(), cash.end(), 0.L);
        for (int j = 0; j < d; ++j) {
            LD a = u[row[j].u];
            auto b = k.edge(i, j);
            auto p = pre.data() + j * q;
            for (int h = 0; h < q; ++h) {
                p[h + q] = p[h] * (flip ? (1.L - b[h]) + a * b[h] : 1.L - a * b[h]);
                cash[h] += p[h] * b[h] * (flip ? 1 - a : a);
            }
        }
        LD val = 0, unselected = flip ? u[i] : 1 - u[i];
        for (int h = 0; h < q; ++h)
            val += cash[h] * k.weight[h];
        z.f += unselected * val;
        z.g[i] -= val;
        std::fill(suf.begin(), suf.end(), 1.L);
        for (int j = d - 1; j >= 0; --j) {
            LD a = u[row[j].u], part = 0;
            auto b = k.edge(i, j);
            auto p = pre.data() + j * q;
            for (int h = 0; h < q; ++h) {
                part += k.weight[h] * b[h] * p[h] * suf[h];
                suf[h] *= flip ? (1.L - b[h]) + a * b[h] : 1.L - a * b[h];
            }
            z.g[row[j].u] += unselected * part;
        }
    }
    if (f.o.reverse)
        for (auto &a : z.g)
            a = -a;
    ++f.o.gradients;
    return z;
}
inline void compensated_add(LD &x, LD &carry, LD delta) {
    LD y = delta - carry, t = x + y;
    carry = (t - x) - y;
    x = t;
}
inline Set exact_feldman(const RevenueExtension &f, int r, Random &rng, WideCount steps) {
    int n = f.graph.n;
    L x(n), loss(n), dx(n), dy(n);
    LD dt = 1.L / steps.convert_to<LD>();
    f.o.progress.phase = "feldman";
    for (WideCount t = 0; t < steps; ++t) {
        auto a = feldman_eval(f, x, false), b = feldman_eval(f, loss, true);
        // Same 55-bisection max-min solver as the reference implementation.
        Vec X(n), Y(n);
        for (int i = 0; i < n; ++i) {
            X[i] = double(x[i]);
            Y[i] = double(1 - loss[i]);
        }
        LP<LD> program(X, Y, a.g, b.g, a.f, b.f);
        LD dual = 0;
        L p = program.solve(r, 55, dual);
        require(ab(sum(p) - r) < 1e-9L, "Feldman quota");
        for (int i = 0; i < n; ++i) {
            compensated_add(x[i], dx[i], dt * p[i] * (1 - x[i]));
            compensated_add(loss[i], dy[i], dt * (1 - p[i]) * (1 - loss[i]));
        }
        ++f.o.progress.lp;
        if (t == 0)
            require(sum(loss) > 0 && sum(x) > 0, "Feldman first step stalled");
    }
    LD m = sum(x), width = n - sum(loss) - m;
    Vec point(n);
    for (int i = 0; i < n; ++i)
        point[i] = double(x[i] + (width > 0 ? (r - m) / width * (1 - loss[i] - x[i]) : 0));
    return pipage(point, r, rng);
}
