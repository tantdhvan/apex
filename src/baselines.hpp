#pragma once
#include "aggarwal_du.hpp"
#include "flow.hpp"
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <boost/numeric/odeint.hpp>
#ifdef REVENUE_BENCHMARK
#include "revenue/extension.hpp"
using Extension = RevenueExtension;
#else
#include "maxcut_extension.hpp"
using Extension = CutExtension;
#endif

inline Set local_search(Oracle &o, Set s, const Set &allowed, int r, bool base_only) {
    Score current = o.value(s);
    Oracle::Center center(o, s, current);
    for (;;) {
        Score best = current;
        int take = -1, drop = -1;
        auto try_move = [&](int i, int j) {
            Score value = center.value(i, j);
            if (value > best) {
                best = value;
                drop = i;
                take = j;
            }
        };
        Ids inside, outside;
        for (int i = 0; i < o.n; ++i)
            if (allowed[i])
                (s[i] ? inside : outside).push_back(i);
        if (!base_only) {
            for (int i : inside)
                try_move(i, -1);
            if (int(inside.size()) < r)
                for (int j : outside)
                    try_move(-1, j);
        }
#ifdef REVENUE_BENCHMARK
        // Same neighborhood and lexicographic tie order, batched by the oracle.
        center.exchange(inside, outside, false, best, drop, take);
#else
        for (int i : inside)
            for (int j : outside)
                try_move(i, j);
#endif
        if (take < 0 && drop < 0)
            return s;
        center.advance(drop, take, best);
        current = best;
        if (drop >= 0)
            s[drop] = 0;
        if (take >= 0)
            s[take] = 1;
    }
}

inline Set lee_or_fadaei(Oracle &o, int r, bool lee) {
    Set all(o.n, 1), initial = first_set(o.n, r);
    Set s1 = local_search(o, initial, all, r, true), allowed(o.n), s2(o.n);
    for (int i = 0; i < o.n; ++i)
        allowed[i] = !s1[i];
    int steps = lee ? 1 : r;
    Score residual_value = 0;
    Oracle::Center center(o, s2, residual_value);
    for (int t = 0; t < steps; ++t) {
        Score best = -1;
        int chosen = -1;
        for (int i = 0; i < o.n; ++i)
            if (allowed[i] && !s2[i]) {
                Score score = center.value(-1, i);
                if (score > best) {
                    best = score;
                    chosen = i;
                }
            }
        center.advance(-1, chosen, best);
        s2[chosen] = 1;
        residual_value = best;
    }
    if (!lee)
        return o.value(s1) >= residual_value ? s1 : s2;
    s2 = local_search(o, s2, allowed, r, false);
    Set a = s2, b = s2;
    int d = r - int(mass(s2)), j = 0;
    for (int i = 0; i < o.n && j < 2 * d; ++i)
        if (!s2[i]) {
            (j < d ? a : b)[i] = 1;
            ++j;
        }
    Set answer = s1;
    Score score = o.value(s1);
    for (auto *s : {&a, &b}) {
        Score z = o.value(*s);
        if (z > score) {
            answer = *s;
            score = z;
        }
    }
    return answer;
}

inline Set random_greedy(Oracle &o, int r, Random &rng) {
    Set s(o.n);
    Ids candidates = indices(o.n);
    std::vector<Score> score(o.n);
    Score current = 0; // The normalized value of the empty set.
    Oracle::Center center(o, s, current);
    for (int t = 0; t < r; ++t) {
        for (int i : candidates)
            score[i] = center.value(-1, i);
        auto better = [&](int a, int b) {
            return score[a] != score[b] ? score[a] > score[b] : a < b;
        };
        std::partial_sort(candidates.begin(), candidates.begin() + r, candidates.end(), better);
        int j = rng.index(r);
        current = score[candidates[j]];
        s[candidates[j]] = 1;
        center.advance(-1, candidates[j], current);
        candidates.erase(candidates.begin() + j);
    }
    return s;
}

// APEX uses the experimental budgets. The augmented baseline uses Appendix A.2.
inline Budget parameters(const std::string &method, int n, int r) {
    Budget b;
    if (method == "APEX") {
        b.ascent = n;
        b.flow = 32;
        b.samples = 8;
        b.shared_marginals = true;
        return b;
    }
    if (method == "feldman")
        b.feldman_steps = WideCount(n) * n * n * n * n;
    if (method != "augmented-ad")
        return b;
    using Real100 = boost::multiprecision::cpp_dec_float_100;
    const Real100 eps("0.1"), rho = Real100(r) / n;
    if (160LL * r <= 21LL * n) {
        Real100 z = 57 * (2 * sqrt(Real100(3)) - 3) * Real100("2.25") * n * n / eps;
        b.ad = ceil(pow(z, 4)).convert_to<WideCount>();
    } else {
        const Real100 q = Real100(21) / 160;
        Real100 j, m;
        j = ceil(64 * n / (sqrt(rho * (1 - rho)) * q * eps));
        Real100 c = 2 * r + sqrt(Real100(r) * (n - r));
        m = ceil(8 * pow(Real100(2560) * 4 * c / (21 * eps), 2) * log(16 * n * j / eps));
        b.flow = j.convert_to<uint64_t>();
        b.samples = m.convert_to<uint64_t>();
    }
    return b;
}

inline Set baseline(const std::string &method, Oracle &o, int r, Random &rng, const Budget &b) {
    if (method == "lee")
        return lee_or_fadaei(o, r, true);
    if (method == "fadaei")
        return lee_or_fadaei(o, r, false);
    if (method == "random-greedy")
        return random_greedy(o, r, rng);
    if (method == "fractional-local")
        return exact_local(Extension(o), r, rng);
    if (method == "feldman")
        return exact_feldman(Extension(o), r, rng, b.feldman_steps);
    if (method == "bfns-flow")
        return exact_flow(Extension(o), r, rng);
    if (method == "bfns-portfolio") {
        Set a = random_greedy(o, r, rng), z = exact_flow(Extension(o), r, rng);
        return o.value(a) >= o.value(z) ? a : z;
    }
    if (method == "augmented-ad") {
        if (160LL * r <= 21LL * o.n)
            return ad::augmented(o, r, rng, b);
        return calibrated_flow(o, r, rng, b, true);
    }
    throw std::runtime_error("unknown method " + method);
}
