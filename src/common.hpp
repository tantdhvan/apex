#pragma once
#include <algorithm>
#include <chrono>
#include <csignal>
#include <boost/multiprecision/cpp_int.hpp>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using Set = std::vector<unsigned char>;
using Vec = std::vector<double>;
using Ids = std::vector<int>;

inline void require(bool ok, const std::string &msg) {
    if (!ok)
        throw std::runtime_error(msg);
}
template <class T> double mass(const T &x) {
    return std::accumulate(x.begin(), x.end(), 0.0);
}
inline Ids indices(int n) {
    Ids v(n);
    std::iota(v.begin(), v.end(), 0);
    return v;
}
struct RunTimeout {};
inline volatile std::sig_atomic_t run_expired = 0;
inline void check_clock() {
    if (run_expired)
        throw RunTimeout{};
}
using WideCount = boost::multiprecision::uint256_t;

struct Random {
    std::mt19937_64 engine;
    explicit Random(uint64_t seed) : engine(seed) {}
    double unit() { return std::generate_canonical<double, 53>(engine); }
    int index(int n) { return std::uniform_int_distribution<int>(0, n - 1)(engine); }
    Set draw(const Vec &p) {
        Set s(p.size());
        for (size_t i = 0; i < s.size(); ++i)
            s[i] = unit() < p[i];
        return s;
    }
};

inline Set first_set(int n, int r) {
    Set s(n);
    std::fill_n(s.begin(), r, 1);
    return s;
}
inline Set pipage(Vec x, int r, Random &rng) {
    require(std::abs(mass(x) - r) < 1e-7, "invalid pipage input mass");
    int left = -1;
    for (int i = 0; i < int(x.size()); ++i) {
        if (x[i] < 1e-12 || x[i] > 1 - 1e-12)
            continue;
        if (left == -1) {
            left = i;
            continue;
        }
        double a = std::min(x[left], 1 - x[i]), b = std::min(1 - x[left], x[i]);
        double move = rng.unit() < a / (a + b) ? b : -a;
        x[left] += move;
        x[i] -= move;
        if (x[left] < 1e-12 || x[left] > 1 - 1e-12)
            left = i;
        if (x[left] < 1e-12 || x[left] > 1 - 1e-12)
            left = -1;
    }
    Set s(x.size());
    for (size_t i = 0; i < s.size(); ++i)
        s[i] = x[i] > .5;
    require(mass(s) == r, "rounding cardinality failure");
    return s;
}

// Budgets for Section 5. The theoretical AD and Feldman horizons may exceed 64 bits.
struct Budget {
    uint64_t flow = 0, samples = 0, ascent = 0;
    WideCount ad = 0, feldman_steps = 0;
    double eps = .1;
    bool shared_marginals = false;
};

#ifdef REVENUE_BENCHMARK
using Score = double;
#include "revenue/oracle.hpp"
#else
using Score = int;
#include "maxcut.hpp"
#endif
