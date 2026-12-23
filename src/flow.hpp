#pragma once
#include "common.hpp"

// Solve the BFNS rate multiplier including jumps at a zero-spread tie.
inline Vec quota(const Vec &a, const Vec &b, int r) {
    int n = int(a.size());
    Vec events;
    for (int i = 0; i < n; ++i) {
        events.push_back(-b[i]);
        events.push_back(a[i]);
    }
    std::sort(events.begin(), events.end());
    auto rate = [&](int i, double l, bool upper) {
        if (a[i] + b[i] <= 1e-13)
            return double(a[i] > l || (upper && a[i] == l));
        return std::clamp((a[i] - l) / (a[i] + b[i]), 0., 1.);
    };
    auto total = [&](double l, bool upper) {
        double z = 0;
        for (int i = 0; i < n; ++i)
            z += rate(i, l, upper);
        return z;
    };
    // First breakpoint whose lower one-sided sum reaches the quota.
    size_t lo = 0, hi = events.size() - 1;
    while (lo < hi) {
        size_t mid = (lo + hi) / 2;
        if (total(events[mid], false) <= r)
            hi = mid;
        else
            lo = mid + 1;
    }
    double l = events[lo], top = total(l, true);
    if (top < r && lo > 0) {
        double prev = events[lo - 1], start = total(prev, false);
        l = prev + (l - prev) * (start - r) / (start - top);
    }
    Vec p(n);
    for (int i = 0; i < n; ++i)
        p[i] = rate(i, l, false);
    double left = r - mass(p);
    for (int i = 0; i < n && left > 0; ++i)
        if (a[i] + b[i] <= 1e-13 && a[i] == l) {
            p[i] = std::min(1., left);
            left -= p[i];
        }
    require(std::abs(mass(p) - r) < 1e-7, "quota solver failed");
    return p;
}

// Reuse one product draw across coordinates, but never across repetitions.
// The base is charged once and each one-bit edit is one set-value query.
inline void accumulate_shared(Oracle &o, const Set &s, Vec &sum, int sign) {
    Score base = o.value(s);
    Oracle::Center center(o, s, base);
    for (int i = 0; i < o.n; ++i) {
        Score delta = s[i] ? base - center.value(i, -1) : center.value(-1, i) - base;
        sum[i] += sign * delta;
    }
}

inline Set flow(Oracle &o, int r, Random &rng, const Budget &budget, Vec *endpoint = nullptr) {
    Vec x(o.n, 0), y(o.n, 1);
    Oracle::Marginal at_x(o), at_y(o);
    for (uint64_t j = 0; j < budget.flow; ++j) {
        Vec a(o.n), b(o.n);
        if (j == 0) {
            // Both Bernoulli laws are point masses. Every repetition has the same value.
            Set empty(o.n), full(o.n, 1);
            Score f0 = o.value(empty), fn = o.value(full);
            Oracle::Center cx(o, empty, f0), cy(o, full, fn);
            for (int i = 0; i < o.n; ++i) {
                a[i] = cx.value(-1, i) - f0;
                b[i] = cy.value(i, -1) - fn;
            }
        } else {
            for (uint64_t m = 0; m < budget.samples; ++m) {
                if (budget.shared_marginals) {
                    accumulate_shared(o, rng.draw(x), a, 1);
                    accumulate_shared(o, rng.draw(y), b, -1);
                    continue;
                }
                // The derived baseline draws a fresh pair of sets per coordinate.
                for (int i = 0; i < o.n; ++i) {
                    Set sx(o.n), sy(o.n);
                    for (int k = 0; k < o.n; ++k) {
                        double u = rng.unit();
                        sx[k] = (u < x[k]);
                        sy[k] = (rng.unit() < y[k]);
                    }
                    a[i] += at_x(sx, i);
                    b[i] -= at_y(sy, i);
                }
            }
            for (int i = 0; i < o.n; ++i) {
                a[i] /= budget.samples;
                b[i] /= budget.samples;
            }
        }
        for (int i = 0; i < o.n; ++i) {
            if (a[i] + b[i] < 0) {
                double correction = -(a[i] + b[i]) / 2;
                a[i] += correction;
                b[i] += correction;
            }
        }
#ifdef REVENUE_BENCHMARK
        Vec lower(o.n);
        for (int i = 0; i < o.n; ++i)
            lower[i] = std::min(a[i], -b[i]);
        Vec p = revenue_rates(a, lower, r);
#else
        Vec p = quota(a, b, r);
#endif
        for (int i = 0; i < o.n; ++i) {
            x[i] += p[i] / budget.flow;
            y[i] -= (1 - p[i]) / budget.flow;
        }
    }
    Set answer = pipage(x, r, rng);
    if (endpoint)
        endpoint->swap(x);
    return answer;
}
inline Set calibrated_flow(Oracle &o, int r, Random &rng, const Budget &budget, bool derived,
                           Vec *endpoint = nullptr) {
    double factor = derived ? 24000. / 1319 : 30, numerator = derived ? 4 : 16;
    int count = int(std::ceil(factor * std::log(numerator / budget.eps)));
    Score L = 0;
    Vec uniform(o.n, double(r) / o.n);
    for (int i = 0; i < count; ++i)
        L = std::max(L, o.value(pipage(uniform, r, rng)));
    if (L == 0)
        return first_set(o.n, r);
    return flow(o, r, rng, budget, endpoint);
}
