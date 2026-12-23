#pragma once
inline Vec feldman_direction(const Vec &a, const Vec &b, double f1, double f2, int r) {
    const int n = int(a.size());
    double offset = f2 + mass(b);
    auto exposed = [&](double lambda) {
        Ids ids = indices(n);
        Vec w(n), z(n);
        for (int i = 0; i < n; ++i)
            w[i] = lambda * a[i] - (1 - lambda) * b[i];
        std::partial_sort(ids.begin(), ids.begin() + r, ids.end(),
                          [&](int i, int j) { return w[i] != w[j] ? w[i] > w[j] : i < j; });
        for (int i = 0; i < r; ++i)
            z[ids[i]] = 1;
        return z;
    };
    auto gap = [&](const Vec &z) {
        double g = f1 - offset;
        for (int i = 0; i < n; ++i)
            g += z[i] * (a[i] + b[i]);
        return g;
    };
    Vec left = exposed(0), right = exposed(1);
    if (gap(left) >= 0)
        return left;
    if (gap(right) <= 0)
        return right;
    double low = 0, high = 1;
    for (int t = 0; t < 55; ++t) {
        double m = (low + high) / 2;
        Vec z = exposed(m);
        if (gap(z) < 0) {
            low = m;
            left = z;
        } else {
            high = m;
            right = z;
        }
    }
    double alpha = -gap(left) / (gap(right) - gap(left));
    for (int i = 0; i < n; ++i)
        left[i] += (right[i] - left[i]) * alpha;
    return left;
}

// The normalized directed cut is quadratic. Recover its coefficients using
// only singleton and unordered-pair set values, charged once per run.
struct CutExtension {
    Ids single;
    std::vector<Ids> weights;
    std::vector<std::pair<int, int>> interactions;
    explicit CutExtension(Oracle &o) : single(o.n), weights(o.n, Ids(o.n)) {
        Set empty(o.n);
        Oracle::Center origin(o, empty, 0);
        for (int i = 0; i < o.n; ++i)
            single[i] = origin.value(-1, i);
        for (int i = 0; i < o.n; ++i) {
            origin.advance(i - 1, i, single[i]);
            for (int j = i + 1; j < o.n; ++j) {
                int w = single[i] + single[j] - origin.value(-1, j);
                if (w) {
                    weights[i][j] = weights[j][i] = w;
                    interactions.emplace_back(i, j);
                }
            }
        }
    }
    Vec gradient(const Vec &x) const {
        check_clock();
        Vec g(single.begin(), single.end());
        for (auto [i, j] : interactions) {
            int w = weights[i][j];
            g[i] -= w * x[j];
            g[j] -= w * x[i];
        }
        return g;
    }
    double value(const Vec &x, const Vec &g) const {
        double sum = 0;
        for (size_t i = 0; i < x.size(); ++i)
            sum += x[i] * (single[i] + g[i]);
        return sum / 2;
    }
};

inline Set exact_local(const CutExtension &f, int r, Random &rng) {
    int n = int(f.single.size());
    Vec x(n);
    std::fill_n(x.begin(), 2 * r, .5);
    for (;;) {
        Vec g = f.gradient(x);
        int from = -1, to = -1;
        double best = 0;
        for (int i = 0; i < n; ++i)
            if (x[i] > 0)
                for (int j = 0; j < n; ++j)
                    if (x[j] == 0) {
                        double diff = (g[j] - g[i]) / 2 + f.weights[i][j] * .25;
                        if (diff > best) {
                            best = diff;
                            from = i;
                            to = j;
                        }
                    }
        if (from < 0)
            return pipage(x, r, rng);
        x[from] = 0;
        x[to] = .5;
    }
}

inline Set exact_feldman(const CutExtension &f, int r, Random &rng, WideCount steps) {
    int n = int(f.single.size());
    Vec x(n), y(n, 1);
    const double dt = 1. / steps.convert_to<double>();
    for (WideCount t = 0; t < steps; ++t) {
        Vec a = f.gradient(x), b = f.gradient(y);
        double fx = f.value(x, a), fy = f.value(y, b);
        for (int i = 0; i < n; ++i) {
            a[i] *= 1 - x[i];
            b[i] *= -y[i];
        }
        Vec z = feldman_direction(a, b, fx, fy, r);
        for (int i = 0; i < n; ++i) {
            x[i] += dt * z[i] * (1 - x[i]);
            y[i] -= dt * (1 - z[i]) * y[i];
        }
    }
    double m1 = mass(x), m2 = mass(y);
    if (m2 > m1)
        for (int i = 0; i < n; ++i)
            x[i] += (r - m1) / (m2 - m1) * (y[i] - x[i]);
    return pipage(x, r, rng);
}

// y=x+(1-t)1, hence the spread is exactly (1-t)*degree.
// Breakpoints in long double avoid cancellation near the meeting time.
inline Vec cut_rates(const Vec &a, const Ids &degree, int r, double gap) {
    const int n = int(a.size());
    std::vector<long double> events;
    for (int i = 0; i < n; ++i) {
        events.push_back((long double)a[i] - (long double)gap * degree[i]);
        events.push_back(a[i]);
    }
    std::sort(events.begin(), events.end());
    auto rate = [&](int i, long double lambda, bool upper) {
        if (degree[i] == 0)
            return double(a[i] > lambda || (upper && a[i] == lambda));
        return double(
            std::clamp(((long double)a[i] - lambda) / ((long double)gap * degree[i]), 0.L, 1.L));
    };
    auto total = [&](long double lambda, bool upper) {
        long double z = 0;
        for (int i = 0; i < n; ++i)
            z += rate(i, lambda, upper);
        return z;
    };
    size_t lo = 0, hi = events.size() - 1;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (total(events[mid], false) > r)
            lo = mid + 1;
        else
            hi = mid;
    }
    long double at = events[lo], above = total(at, true);
    Vec p(n);
    if (above >= r) {
        for (int i = 0; i < n; ++i)
            p[i] = rate(i, at, false);
        double left = r - mass(p);
        for (int i = 0; i < n && left > 0; ++i)
            if (degree[i] == 0 && a[i] == at) {
                p[i] = std::min(left, 1.);
                left -= p[i];
            }
    } else {
        require(lo > 0, "missing multiplier bracket");
        long double prev = events[lo - 1], before = total(prev, false);
        // Interpolate rates on the affine segment to avoid subtracting two
        // nearly equal multipliers at the end of the flow.
        long double alpha = (before - r) / (before - above);
        for (int i = 0; i < n; ++i)
            p[i] = double((1 - alpha) * rate(i, prev, false) + alpha * rate(i, at, true));
    }
    require(std::abs(mass(p) - r) < 1e-9, "continuous quota");
    return p;
}
inline Vec flow_endpoint(const CutExtension &f, int r, double tol) {
    namespace ode = boost::numeric::odeint;
    int n = int(f.single.size());
    Ids degree(n);
    Vec x(n);
    for (auto [i, j] : f.interactions) {
        int w = f.weights[i][j];
        degree[i] += w;
        degree[j] += w;
    }
    // Integrate in the published time coordinate; sum(dx/dt)=r.
    auto rhs = [&](const Vec &v, Vec &dv, double t) {
        double gap = 1 - t;
        dv = cut_rates(f.gradient(v), degree, r, gap);
    };
    auto stepper = ode::make_controlled(tol, tol, ode::runge_kutta_dopri5<Vec>());
    double end = 1 - tol;
    ode::integrate_adaptive(stepper, rhs, x, 0., end, .01);
    Vec tail;
    rhs(x, tail, end);
    for (int i = 0; i < n; ++i)
        x[i] += (1 - end) * tail[i];
    require(std::abs(mass(x) - r) < 1e-7, "continuous endpoint mass");
    return x;
}
inline Set exact_flow(const CutExtension &f, int r, Random &rng) {
    return pipage(flow_endpoint(f, r, 1e-9), r, rng);
}
