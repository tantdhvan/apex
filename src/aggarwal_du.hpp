#pragma once
#include "common.hpp"
#include <array>

// Aggarwal--Du, arXiv:2610.21072v3, eqs. (19)-(23), (60)-(71)
// and Appendix A.2. Polynomials are evaluated in the cell coordinate tau.
namespace ad {
constexpr double C = 2.25;
inline const double b = std::sqrt(3.) / 2, s = 1 - b, alpha = b / (1 + b);
inline double rho(double t) {
    return 1 + (32 * std::sqrt(3.) - 49) * t / 6 + t * t / 4;
}
inline double chi(double t) {
    return -7. / 11 + 498. / 2585 * t + (27453. / 2585 - 6 * std::sqrt(3.)) * t * t;
}
using Poly = std::array<double, 3>;
using Cells = std::array<Poly, 3>;
inline double at(const Poly &p, double u) {
    return p[0] + u * (p[1] + u * p[2]);
}
inline int cell(double t) {
    return std::min(2, int(3 * t));
}
inline double at(const Cells &w, double t) {
    int c = cell(t);
    return at(w[c], 3 * t - c);
}
inline double integral(const Poly &p) {
    return p[0] + p[1] / 2 + p[2] / 3;
}

struct Weights {
    Cells w2{}, d1{}, w{}, minus{}, plus{};
    double m0, mu;
    static double surd(long double a, long double b1, long double den) {
        return double((a + b1 * std::sqrt(3.L)) / den);
    }
    Weights() {
        double x1 = surd(732757679081307549.L, -421884958006614179.L, 886251242590164.L);
        double x2 = surd(-2471805350940187377.L, 1428984631173674621.L, 13293768638852460.L);
        double x3 = surd(4900573148909313285.L, -2821022381473742974.L, 8862512425901640.L);
        double x4 = surd(-236106390108471748.L, 136421826784993603.L, 492361801438980.L);
        double x5 = surd(78584702413247781.L, -45851528760058348.L, 984723602877960.L);
        double x6 = surd(913290229649748330.L, -527257270841077259.L, 5908341617267760.L);
        double chi2 = 27453. / 2585 - 6 * std::sqrt(3.), a = (32 * std::sqrt(3.) - 49) / 6;
        double c2 = chi2 / (9 * b);
        w2 = {Poly{0, 0, c2}, Poly{0, x1 / 3, c2}, Poly{x2, x3 / 3, c2}};
        m0 = alpha * rho(1) - (1 - alpha) * chi(1) - 1;
        double m2 = (chi(1) + (1 + b) * m0) / b, den = 2 * (1 + b) + s / b;
        double d2 = (.5 - chi2 / alpha) / s;
        auto chider = [&](double t) { return 498. / 2585 + 2 * chi2 * t; };
        double delta = m2 + m0 / b +
                       (den / (1 + b) * (chi(1) - chider(1) - b * at(w2, 1)) +
                        (1 + 3 * b) * at(w2, 1) + 2 * (a + .5 + chider(1) - rho(1) - chi(1))) /
                           s;
        double end = m2 + m0 / b;
        std::array<double, 3> slopes{x4, x5, delta - 2 * d2 / 3};
        for (int c = 2; c >= 0; --c) {
            double l = slopes[c] / 3, q = d2 / 9;
            d1[c] = {end - l - q, l, q};
            end = d1[c][0];
        }
        // Differentiate W in (115) on each open cell; w = -W'.
        for (int c = 0; c < 3; ++c) {
            auto density = [&](double u) {
                double t = (c + u) / 3, mp = c == 0 ? x6 * (1 - 3 * t) : 0,
                       mpd = c == 0 ? -3 * x6 : 0;
                return ((1 + 3 * b) * at(w2[c], u) + 2 * (a + t / 2 + chider(t)) -
                        2 * (rho(t) + chi(t)) - s * 3 * (d1[c][1] + 2 * u * d1[c][2]) +
                        s * at(d1[c], u) - 2 * mp - t * mpd) /
                       den;
            };
            double z = density(0), h = density(.5), f = density(1);
            double q = 2 * (f + z - 2 * h);
            w[c] = {z, f - z - q, q};
        }
        mu = m0;
        double lambda = m2;
        for (int c = 0; c < 3; ++c) {
            mu += integral(w[c]) / 3;
            lambda += integral(w2[c]) / 3;
        }
        double kappa = (1 - alpha) / b - lambda;
        double factor = (2 * b - 1) / b, g0 = factor * mu - kappa;
        auto family = [&](double v) {
            Cells d{};
            auto theta = [&](int c, int j) { return -w2[c][j] - factor * w[c][j]; };
            double th = theta(0, 0) + theta(0, 1) + theta(0, 2);
            d[0] = {g0, v, (g0 + th - 2 * v) / 5};
            for (int c = 1; c < 3; ++c) {
                double start = at(d[c - 1], 1), linear = (theta(c, 0) + start) / 3;
                d[c] = {start, linear, (theta(c, 1) + linear) / 6};
            }
            return d;
        };
        auto d0 = family(0);
        minus = family((m2 + factor * m0 - at(d0, 1)) * 108 / 125);
        // Middle Bernstein coefficient of phi_(1/2) on cell 1.
        auto middle = [](const Poly &p) { return p[0] + p[1] / 2; };
        double mid = 1 + a / 6 - s * (middle(d0[0]) + middle(d1[0])) / 2 -
                     (2 * b - 1) * middle(minus[0]) / 4;
        plus = family((mid - 269. / 274) * 4 / s);
        require(m0 >= 0 && mu <= 1 && mu >= m0, "AD time-law masses");
    }
    double phi(double q, double t) const {
        if (q <= b) {
            double z = (2 * q - 1) / (2 * b - 1);
            return rho(t) - s * (at(plus, t) + at(d1, t)) / 2 -
                   (2 * b - 1) * (1 - z * z) * at(minus, t) / 4;
        }
        double z = (q - b) / s;
        return rho(t) - s * ((1 - z) * (1 - z) * at(plus, t) + (1 - z * z) * at(d1, t)) / 2;
    }
    double large_time(Random &rng) const {
        double z = rng.unit();
        if (z < 1 - mu)
            return 0;
        if (z >= 1 - m0)
            return 1;
        // Rejection envelope from the Bernstein coefficients on every cell.
        double bound = 0;
        for (auto &p : w)
            bound = std::max({bound, p[0], p[0] + p[1] / 2, at(p, 1)});
        for (;;) {
            double t = rng.unit();
            if (rng.unit() * bound < at(w, t))
                return t;
        }
    }
};

inline double tilted_integral(double x, double lo, double hi) {
    // Five-point Gauss-Legendre on a smooth exponential times a quadratic.
    constexpr double z[] = {0, .5384693101056831, -.5384693101056831, .906179845938664,
                            -.906179845938664};
    constexpr double w[] = {.5688888888888889, .4786286704993665, .4786286704993665,
                            .2369268850561891, .2369268850561891};
    double sum = 0;
    for (int j = 0; j < 5; ++j) {
        double t = (lo + hi + (hi - lo) * z[j]) / 2;
        sum += w[j] * std::exp(-t * x) * rho(t);
    }
    return sum * (hi - lo) / 2;
}
inline double tilted_time(double x, double lo, Random &rng) {
    for (;;) {
        double t = lo + (1 - lo) * rng.unit();
        if (rng.unit() * rho(1) < std::exp(-t * x) * rho(t))
            return t;
    }
}
inline Vec field(Oracle &o, const Vec &x, const Vec &p, Random &rng) {
    static const Weights weights;
    int n = o.n;
    Ids small, large;
    for (int i = 0; i < n; ++i)
        (x[i] <= s ? small : large).push_back(i);
    auto q = [&](int i) { return std::max(x[i], 1 - x[i]); };
    std::stable_sort(large.begin(), large.end(), [&](int i, int j) { return q(i) > q(j); });
    std::stable_sort(small.begin(), small.end(), [&](int i, int j) { return x[i] > x[j]; });
    Vec g(n);
    // Partial derivatives of a multilinear extension are constant along
    // the queried coordinate, so its position on its own segment is immaterial.
    Oracle::Marginal cached(o);
    auto marginal = [&](int i, const Vec &y) {
        Set set = rng.draw(y);
        return cached(set, i);
    };
    for (size_t k = 0; k < large.size(); ++k) {
        if (rng.unit() * C >= 1)
            continue;
        int i = large[k];
        double t = weights.large_time(rng);
        Vec y(n);
        for (int j : small)
            y[j] = -std::expm1(-t * x[j]);
        bool upper = rng.unit() < p[i];
        for (size_t h = 0; h < large.size(); ++h)
            y[large[h]] = h < k ? p[large[h]] : double(upper);
        g[i] = C * marginal(i, y);
    }
    for (size_t k = 0; k < small.size(); ++k) {
        int i = small[k];
        double A = tilted_integral(x[i], 0, 1), B = .8 * tilted_integral(x[i], 2. / 3, 1);
        double chain = A - B - 1, z = rng.unit() * C;
        require(chain >= -1e-10 && chain + A + B <= C + 1e-10, "AD term masses");
        if (z >= chain + A + B)
            continue;
        Vec y(n);
        int sign = 1;
        if (z < chain) {
            sign = -1;
            for (int j : large)
                y[j] = 1;
            for (size_t h = 0; h < k; ++h)
                y[small[h]] = 1;
        } else {
            bool upper_chain = z >= chain + A;
            double t = tilted_time(x[i], upper_chain ? 2. / 3 : 0, rng);
            for (int j : small)
                y[j] = -std::expm1(-t * x[j]);
            if (upper_chain) {
                sign = -1;
                for (int j : large)
                    y[j] = 1;
                for (size_t h = 0; h < k; ++h)
                    y[small[h]] = 1;
            } else if (!large.empty()) {
                double draw = rng.unit() * rho(t);
                // Zero block, recovered block, then telescoping prefix terms in (63).
                if (draw >= -chi(t)) {
                    draw += chi(t);
                    double last = weights.phi(q(large.back()), t);
                    size_t prefix = large.size();
                    if (draw >= last + chi(t)) {
                        draw -= last + chi(t);
                        double prev = rho(t);
                        for (size_t h = 0; h < large.size(); ++h) {
                            double curr = weights.phi(q(large[h]), t);
                            if (draw < prev - curr || h + 1 == large.size()) {
                                prefix = h;
                                break;
                            }
                            draw -= prev - curr;
                            prev = curr;
                        }
                    }
                    for (size_t h = 0; h < large.size(); ++h)
                        y[large[h]] = h < prefix ? p[large[h]] : 1.;
                }
            }
        }
        g[i] = sign * C * marginal(i, y);
    }
    return g;
}

struct Atom {
    double weight;
    Set set;
};
inline Set round_action(std::vector<Atom> atoms, const Vec &x, const Vec &p, int r, Random &rng) {
    const int n = int(x.size());
    for (int i = 0; i < n; ++i) {
        double remove = x[i] - p[i];
        size_t count = atoms.size();
        for (size_t j = 0; j < count && remove > 1e-14; ++j)
            if (atoms[j].set[i]) {
                double w = atoms[j].weight;
                if (w <= remove + 1e-14) {
                    atoms[j].set[i] = 0;
                    remove -= w;
                } else {
                    Atom part = atoms[j];
                    part.set[i] = 0;
                    part.weight = remove;
                    atoms[j].weight -= remove;
                    atoms.push_back(std::move(part));
                    remove = 0;
                }
            }
        require(remove < 1e-9, "AD decomposition thinning");
    }
    for (auto &atom : atoms) {
        int missing = r - int(mass(atom.set));
        atom.set.resize(n + r);
        for (int j = 0; j < missing; ++j)
            atom.set[n + j] = 1;
    }
    Atom sum = atoms.front();
    for (size_t j = 1; j < atoms.size(); ++j) {
        Atom &other = atoms[j];
        Ids left, right;
        for (int i = 0; i < n + r; ++i)
            if (sum.set[i] != other.set[i])
                (sum.set[i] ? left : right).push_back(i);
        require(left.size() == right.size(), "AD swap bases");
        for (size_t k = 0; k < left.size(); ++k) {
            if (rng.unit() < sum.weight / (sum.weight + other.weight)) {
                other.set[left[k]] = 1;
                other.set[right[k]] = 0;
            } else {
                sum.set[left[k]] = 0;
                sum.set[right[k]] = 1;
            }
        }
        sum.weight += other.weight;
    }
    sum.set.resize(n);
    return sum.set;
}
inline Set augmented(Oracle &o, int r, Random &rng, const Budget &budget) {
    Set empty(o.n);
    Oracle::Center center(o, empty);
    Score v0 = center.value();
    for (int i = 0; i < o.n; ++i)
        v0 = std::max(v0, center.value(-1, i));
    Set answer = empty;
    if (v0 > 0) {
        Vec x(o.n), sum_g(o.n), saved_x, saved_p;
        std::vector<Atom> atoms{{1, empty}}, saved;
        WideCount chosen;
        if (budget.ad <= std::numeric_limits<int>::max())
            chosen = rng.index(budget.ad.convert_to<int>()) + 1;
        else {
            const unsigned bits = boost::multiprecision::msb(budget.ad - 1) + 1;
            do {
                chosen = 0;
                for (unsigned offset = 0; offset < bits; offset += 64)
                    chosen |= WideCount(rng.engine()) << offset;
                chosen &= (WideCount(1) << bits) - 1;
            } while (chosen >= budget.ad);
            ++chosen;
        }
        double reg = 0;
        for (WideCount t = 1; t <= budget.ad; ++t) {
            Vec p(o.n);
            for (int i = 0; i < o.n; ++i)
                p[i] = x[i] <= s ? -std::expm1(-x[i]) : x[i] / (b + x[i]);
            if (t == chosen) {
                saved = atoms;
                saved_p = p;
                saved_x = x;
            }
            Vec g = field(o, x, p, rng), score(o.n);
            reg += 2 * C * o.n * v0 * std::pow(double(t), -.25);
            for (int i = 0; i < o.n; ++i) {
                sum_g[i] += g[i];
                score[i] = sum_g[i] - reg * x[i];
            }
            Ids order = indices(o.n);
            std::stable_sort(order.begin(), order.end(),
                             [&](int i, int j) { return score[i] > score[j]; });
            Set vertex(o.n);
            for (int k = 0; k < r && score[order[k]] > 0; ++k)
                vertex[order[k]] = 1;
            double eta = 1 / std::sqrt(double(t));
            for (int i = 0; i < o.n; ++i)
                x[i] += eta * (vertex[i] - x[i]);
            if (t == 1)
                atoms.clear();
            else
                for (auto &atom : atoms)
                    atom.weight *= 1 - eta;
            atoms.push_back({eta, std::move(vertex)});
        }
        answer = round_action(std::move(saved), saved_x, saved_p, r, rng);
    }
    Ids rest;
    for (int i = 0; i < o.n; ++i)
        if (!answer[i])
            rest.push_back(i);
    std::shuffle(rest.begin(), rest.end(), rng.engine);
    int d = r - int(mass(answer));
    for (int j = 0; j < d; ++j)
        answer[rest[j]] = 1;
    return answer;
}
} // namespace ad
