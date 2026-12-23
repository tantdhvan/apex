#pragma once
#include "flow.hpp"

// Experimental APEX (Section 5.2). All iterates use the oriented rank r.
inline Vec project(const Vec &v, int r) {
    double lo = *std::min_element(v.begin(), v.end()) - 1,
           hi = *std::max_element(v.begin(), v.end());
    for (int step = 0; step < 60; ++step) {
        double m = (lo + hi) / 2, z = 0;
        for (double a : v)
            z += std::clamp(a - m, 0., 1.);
        if (z > r)
            lo = m;
        else
            hi = m;
    }
    Vec x(v.size());
    for (size_t i = 0; i < v.size(); ++i)
        x[i] = std::clamp(v[i] - hi, 0., 1.);
    return x;
}
inline Set projected_ascent(Oracle &o, int r, Random &rng, const Budget &budget,
                            Set &singleton_start) {
    double U = 0, rho = double(r) / o.n,
           c = (std::sqrt(rho * rho + 4 * (1 - rho) * (1 - rho)) - rho) / 2;
    for (int j = 0; j < std::ceil(7 * std::log(16 / budget.eps)); ++j)
        U = std::max(U, double(o.value(rng.draw(Vec(o.n, .5)))));
    if (U == 0)
        return first_set(o.n, r);
    double gamma = std::sqrt(2. * r) / (8 * o.n * U * std::sqrt(budget.ascent));
    Vec x(o.n, rho), saved;
    // The top r singletons give both a warm start and a second candidate.
    {
        Oracle::Center empty(o, Set(o.n), 0);
        Ids order = indices(o.n);
        std::vector<Score> scores(o.n);
        for (int i : order)
            scores[i] = empty.value(-1, i);
        std::stable_sort(order.begin(), order.end(),
                         [&](int i, int j) { return scores[i] > scores[j]; });
        singleton_start.assign(o.n, 0);
        for (int j = 0; j < r; ++j)
            singleton_start[order[j]] = 1;
        for (int i = 0; i < o.n; ++i)
            x[i] = .5 * (singleton_start[i] + rho);
    }
    Oracle::Marginal marginal(o);
    for (uint64_t t = 1; t <= budget.ascent; ++t) {
        Vec p(o.n), mu(o.n);
        for (int i = 0; i < o.n; ++i) {
            p[i] = x[i] / (c + x[i]);
            mu[i] = x[i] * (1 - x[i]) / c;
        }
        Ids order = indices(o.n);
        std::stable_sort(order.begin(), order.end(), [&](int i, int j) { return mu[i] < mu[j]; });
        int k = rng.index(o.n), i = order[k];
        bool upper = rng.unit() < p[i];
        Vec y(o.n, double(upper));
        for (int j = 0; j < k; ++j)
            y[order[j]] = p[order[j]];
        // The estimator drops i, so the position on the i-segment has no effect.
        Set draw = rng.draw(y);
        double grad = double(o.n) * marginal(draw, i);
        // Reservoir sampling retains one transformed point uniformly.
        if (std::uniform_int_distribution<uint64_t>(0, t - 1)(rng.engine) == 0)
            saved = p;
        x[i] += gamma * grad;
        x = project(x, r);
    }
    double m = mass(saved);
    if (m < r)
        for (double &z : saved)
            z += (r - m) / (o.n - m) * (1 - z);
    else
        for (double &z : saved)
            z *= r / m;
    return pipage(saved, r, rng);
}

#ifndef REVENUE_BENCHMARK
struct Move {
    int drop = -1, add = -1, delta = 0;
};

// For these simple unit-weight cuts the joint edit gains the sum of the
// individual changes plus 0, 1 or 2 arcs between the two endpoints.
// Once a pair with maximum separate sum U has been examined, sums <= U-2
// cannot strictly improve on it. Preserve the first maximizer in scan order.
inline Move best_swap(Oracle::Center &center, const Set &s, int cut) {
    int n = int(s.size()), mx[2] = {-2 * n, -2 * n};
    Ids changes(n), bucket[2][2];
    for (int i = 0; i < n; ++i) {
        changes[i] = (s[i] ? center.value(i, -1) : center.value(-1, i)) - cut;
        mx[s[i]] = std::max(mx[s[i]], changes[i]);
    }
    int upper = mx[1] + mx[0] + 2;
    Move best;
    if (upper <= 0)
        return best;
    for (int i = 0; i < n; ++i) {
        int gap = mx[s[i]] - changes[i];
        if (gap <= 1)
            bucket[s[i]][gap].push_back(i);
    }
    for (int gap = 0; gap < 2; ++gap) {
        if (best.delta >= upper - gap)
            break;
        for (int d = 0; d <= gap; ++d)
            for (int i : bucket[1][d])
                for (int j : bucket[0][gap - d]) {
                    int delta = center.value(i, j) - cut;
                    if (delta > best.delta)
                        best = {i, j, delta};
                    if (best.delta == upper - gap)
                        return best;
                }
    }
    return best;
}

#endif

inline Set apex(Oracle &o, int r, Random &rng, const Budget &budget, Score &score) {
    Set s;
    if (125LL * r <= 24LL * o.n) {
        Set singleton;
        Set rounded = projected_ascent(o, r, rng, budget, singleton);
        if (singleton.empty()) {
            s = std::move(rounded);
            score = o.value(s);
        } else {
            score = o.value(singleton);
            Score alternative = o.value(rounded);
            if (alternative > score) {
                s = std::move(rounded);
                score = alternative;
            } else
                s = std::move(singleton);
        }
    } else {
        Vec endpoint;
        Set first = calibrated_flow(o, r, rng, budget, false, &endpoint);
        score = -1;
        for (int t = 0; t < (endpoint.empty() ? 1 : 256); ++t) {
            Set candidate = t ? pipage(endpoint, r, rng) : std::move(first);
            Score value = o.value(candidate);
            if (value > score) {
                score = value;
                s = std::move(candidate);
            }
        }
    }

    // Both applications choose the best strictly improving one-swap move.
#ifdef REVENUE_BENCHMARK
    o.progress.phase = "swap";
    Oracle::Center center(o, s, score);
    for (int64_t scan = 0; scan <= int64_t(r) * (o.n - r); ++scan) {
        Ids inside, outside;
        for (int i = 0; i < o.n; ++i) {
            (s[i] ? inside : outside).push_back(i);
            // Single-edit values in Algorithm 3's tie order.
            center.value(s[i] ? i : -1, s[i] ? -1 : i);
        }
        double best = score;
        int drop = -1, take = -1;
        center.exchange(inside, outside, true, best, drop, take);
        if (best <= score)
            break;
        ++o.progress.moves;
        center.advance(drop, take, best);
        s[drop] = 0;
        s[take] = 1;
        score = best;
    }
#else
    Oracle::Center center(o, s, score);
    for (;;) {
        Move step = best_swap(center, s, score);
        if (step.delta == 0)
            break;
        score += step.delta;
        center.advance(step.drop, step.add, score);
        s[step.drop] = 0;
        s[step.add] = 1;
    }
#endif
    return s;
}
