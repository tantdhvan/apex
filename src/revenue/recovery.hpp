#pragma once
#include <boost/multiprecision/mpfr.hpp>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
namespace mp = boost::multiprecision;
constexpr unsigned recovery_digits = 80;
using R = mp::number<mp::mpfr_float_backend<recovery_digits, mp::allocate_stack>, mp::et_off>;
using Clock = std::chrono::steady_clock;
inline void ensure(bool ok, const std::string &msg) {
    if (!ok)
        throw std::runtime_error(msg);
}
// g(T) = f(V minus T). A scalar reply and public vertex IDs are the only inputs.
struct Values {
    virtual R value(int i, int j = -1, int k = -1) = 0;
    virtual ~Values() = default;
};
using RecoveredArcs = std::vector<std::tuple<int, int, double>>;
// Public n and a scalar complement-value interface only.
RecoveredArcs reconstruct(int n, bool directed, Values &oracle);
