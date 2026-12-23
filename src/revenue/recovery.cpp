#include "recovery.hpp"
#include <map>
#include <queue>
#include <tuple>
namespace {

// Numerical guards at 80 decimal digits.
const R tol("1e-29"), tiny("1e-53");
R root(R a) {
    ensure(a >= -tol, "negative radicand " + a.str());
    return a <= tiny ? R(0) : sqrt(a);
}
struct Arc {
    int i, j; // j -> i
    R p = 0;  // p_ij=s_i-sqrt(D_i-w_ij)
    bool positive = false;
};
struct Pair {
    R b; // p_ij+p_ji
    std::string rule;
    int round = -1;
};
struct Triple {
    int i, j, k;
    R g;
};
struct Link {
    int to, kind;
    R par;
}; // 0 pair, 1 wedge, 2 row balance
using Lists = std::vector<std::vector<Link>>;
struct Component {
    int size = 0;
    std::vector<int> cycle;
};
struct Recovery {
    const int n;
    Values &query;
    std::vector<R> s, D;
    std::vector<int> index;
    std::vector<std::vector<int>> nb;
    std::vector<Arc> arcs;
    std::vector<Pair> pairs;
    Lists links;
    std::vector<std::pair<int, int>> zeros;
    std::vector<Triple> triples;
    std::vector<int> pending;
    size_t head = 0;
    std::map<std::string, long long> stats;
    std::map<std::string, double> times;
    std::vector<std::pair<int, int>> components;
    int found = 0, round = 0;
    R mu2 = 0, mu3 = 0, minDef = 1, minPair = 1, maxCheck = 0, maxRow = 0, maxTriple = 0;
    Clock::time_point start = Clock::now(), tick = start;
    Recovery(int n, Values &q) : n(n), query(q), s(n), D(n), index(n * n, -1), nb(n) {}
    int id(int i, int j) const { return index[i * n + j]; }
    bool solved(int a) const { return pairs[a / 2].round >= 0; }
    R weight(int a) const {
        const auto &v = arcs[a];
        ensure(solved(a), "unknown weight");
        return v.p * (2 * s[v.i] - v.p);
    }
    R total(int i, int j) const {
        int a = id(i, j);
        return a < 0 ? s[i] + s[j] : s[i] + s[j] - pairs[a / 2].b;
    }
    void clocked(const std::string &name) {
        auto now = Clock::now();
        times[name] = std::chrono::duration<double>(now - tick).count();
        tick = now;
    }
    void link(int a, int b, int kind, const R &par) {
        links[a].push_back({b, kind, par});
        links[b].push_back({a, kind, par});
    }
    void acquire() {
        stats["n"] = n;
        for (int i = 0; i < n; ++i) {
            s[i] = query.value(i);
            D[i] = s[i] * s[i];
        }
        clocked("singletons");
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j) {
                R b = s[i] + s[j] - query.value(i, j);
                ensure(b >= -tiny, "pair sign");
                if (b <= tiny)
                    continue;
                minPair = std::min(minPair, b);
                mu2 += b;
                int a = int(arcs.size());
                index[i * n + j] = a;
                index[j * n + i] = a + 1;
                arcs.push_back({i, j});
                arcs.push_back({j, i});
                nb[i].push_back(j);
                nb[j].push_back(i);
                pairs.push_back({b, "", -1});
            }
        links.resize(arcs.size());
        for (int a = 0; a < int(arcs.size()); a += 2)
            link(a, a + 1, 0, pairs[a / 2].b);
        stats["weak_edges"] = pairs.size();
        stats["singletons"] = n;
        stats["pairs"] = 1LL * n * (n - 1) / 2;
        clocked("pairs");
        for (int i = 0; i < n; ++i) {
            const int d = int(nb[i].size());
            stats["wedge_sum"] += 1LL * d * (d - 1) / 2;
            for (int l = 0; l < d; ++l)
                for (int h = l + 1; h < d; ++h) {
                    int j = nb[i][l], k = nb[i][h];
                    bool triangle = id(j, k) >= 0;
                    if (triangle && i > j)
                        continue; // nb is sorted. One query per triple.
                    int a = id(i, j), b = id(i, k);
                    R g = query.value(i, j, k);
                    R c = s[i] + s[j] + s[k] - pairs[a / 2].b - pairs[b / 2].b - g;
                    if (triangle)
                        c -= pairs[id(j, k) / 2].b;
                    ensure(c >= -tiny, "triple sign");
                    if (c <= tiny)
                        c = 0;
                    else {
                        mu3 += c;
                        minDef = std::min(minDef, c);
                    }
                    triples.push_back({i, j, k, g});
                    if (triangle) {
                        ++stats["triangles"];
                        continue;
                    }
                    ++stats["open_wedges"];
                    if (c > 0) {
                        link(a, b, 1, c);
                        arcs[a].positive = arcs[b].positive = true;
                        ++stats["positive_wedges"];
                    } else
                        zeros.emplace_back(a, b);
                }
        }
        stats["zero_wedges"] = zeros.size();
        stats["triples"] = triples.size();
        stats["nonzero_witness_arcs"] =
            std::count_if(arcs.begin(), arcs.end(), [](const Arc &a) { return a.positive; });
        stats["queries"] = stats["singletons"] + stats["pairs"] + stats["triples"];
        stats["bound_actual_m"] =
            stats["singletons"] + stats["pairs"] + stats["weak_edges"] * (n - 2) / 2;
        ensure(stats["triples"] == stats["wedge_sum"] - 2 * stats["triangles"] &&
                   stats["queries"] <= stats["bound_actual_m"],
               "triple accounting");
        clocked("triples");
    }
    void assign(int a, R p, const std::string &rule) {
        auto &e = pairs[a / 2];
        if (solved(a)) {
            maxCheck = std::max(maxCheck, abs(arcs[a].p - p));
            ensure(abs(arcs[a].p - p) < tol, "conflicting recovery " + rule);
            return;
        }
        for (int v : {a, a ^ 1}) {
            auto &t = arcs[v];
            R x = v == a ? p : e.b - p;
            ensure(x >= -tol && x <= s[t.i] + tol, "bad p " + rule + " " + x.str());
            if (abs(x) < tol)
                x = 0;
            if (abs(x - s[t.i]) < tol)
                x = s[t.i];
            ensure(!t.positive || x > 0, "zero for positive witness");
            t.p = x;
            t.positive = x > 0;
            pending.push_back(v);
        }
        e.rule = rule;
        e.round = round;
        ++found;
    }
    void assignWeight(int a, R w, const std::string &rule) {
        int i = arcs[a].i;
        ensure(w >= -tol && w <= D[i] + tol, "infeasible weight " + rule);
        R t = D[i] - w;
        assign(a, s[i] - (abs(t) < tol ? R(0) : root(t)), rule);
    }
    R transform(int from, const Link &e, const R &x) const {
        int i = arcs[from].i;
        if (e.kind == 0)
            return e.par - x;
        if (e.kind == 1)
            return e.par * (s[i] + e.par / 2) / (x + e.par) - e.par;
        R r = D[i] - e.par + x * (2 * s[i] - x);
        return s[i] - sqrt(std::max(R(0), r));
    }
    void propagate(const std::string &rule) {
        while (head < pending.size()) {
            int a = pending[head++];
            for (const auto &e : links[a])
                if (!solved(e.to))
                    assign(e.to, transform(a, e, arcs[a].p), e.kind == 2 ? "R3_transfer" : rule);
        }
    }
    // Parent paths to the lowest common ancestor and one same-parity edge.
    // A cycle is recorded as a list of vertices; edge indices are looked up below.
    std::vector<int> path(int a, int b, const std::vector<int> &par,
                          const std::vector<int> &depth) {
        std::vector<int> left, right;
        while (a != b) {
            if (depth[a] >= depth[b]) {
                left.push_back(a);
                a = par[a];
            } else {
                right.push_back(b);
                b = par[b];
            }
        }
        left.push_back(a);
        left.insert(left.end(), right.rbegin(), right.rend());
        ensure(left.size() % 2 == 1, "not odd");
        return left;
    }
    std::vector<Component> census() {
        std::vector<int> par(arcs.size(), -1), depth(arcs.size(), -1);
        std::vector<Component> result;
        for (int start = 0; start < int(arcs.size()); ++start)
            if (!solved(start) && depth[start] < 0) {
                std::queue<int> q;
                q.push(start);
                depth[start] = 0;
                Component component;
                while (!q.empty()) {
                    int a = q.front();
                    q.pop();
                    ++component.size;
                    for (auto &e : links[a]) {
                        int b = e.to;
                        if (solved(b))
                            continue;
                        if (depth[b] < 0) {
                            depth[b] = depth[a] + 1;
                            par[b] = a;
                            q.push(b);
                        } else if ((depth[a] + depth[b]) % 2 == 0 && component.cycle.empty())
                            component.cycle = path(a, b, par, depth);
                    }
                }
                result.push_back(std::move(component));
            }
        return result;
    }
    void solveOdd(const std::vector<int> &cycle, const std::string &rule) {
        // Bisection on the clipped, nonincreasing composition is stable, also
        // for the square-root maps in R3. Its feasible fixed point is unique.
        std::vector<Link> edges;
        for (size_t k = 0; k < cycle.size(); ++k) {
            int a = cycle[k], b = cycle[(k + 1) % cycle.size()];
            auto it =
                std::find_if(links[a].begin(), links[a].end(), [&](auto &e) { return e.to == b; });
            ensure(it != links[a].end(), "cycle error");
            edges.push_back(*it);
        }
        R lo = 0, hi = s[arcs[cycle[0]].i];
        for (int iter = 0; iter < 4 * int(recovery_digits); ++iter) {
            R m = (lo + hi) / 2;
            if (m == lo || m == hi)
                break;
            R x = m;
            for (size_t k = 0; k < cycle.size(); ++k) {
                R y = transform(cycle[k], edges[k], x);
                x = std::max(R(0), std::min(s[arcs[edges[k].to].i], y));
            }
            if (x > m)
                lo = m;
            else
                hi = m;
        }
        assign(cycle[0], (lo + hi) / 2, rule);
        propagate(rule + "_propagation");
    }
    void rowRules(bool addLinks) {
        for (int i = 0; i < n; ++i) {
            std::vector<int> open;
            R r = D[i];
            for (int j : nb[i]) {
                int a = id(i, j);
                if (solved(a))
                    r -= weight(a);
                else
                    open.push_back(a);
            }
            ensure(r >= -tol, "negative residual " + r.str());
            if (open.empty()) {
                ensure(abs(r) < tol, "row inconsistency");
                continue;
            }
            if (abs(r) < tol) {
                for (int a : open)
                    assign(a, 0, s[i] == 0 ? "R1" : "R2_zero");
            } else if (open.size() == 1)
                assignWeight(open[0], r, "R2_last");
            else if (addLinks && open.size() == 2) {
                bool exists = false;
                for (auto &e : links[open[0]])
                    if (e.to == open[1] && e.kind == 2)
                        exists = true;
                if (!exists) {
                    link(open[0], open[1], 2, r);
                    ++stats["row_links"];
                }
            }
        }
    }
    void triangleRules() {
        struct Quadratic {
            bool active = false;
            R alpha = 0, beta = 0;
        };
        std::vector<Quadratic> cache(pairs.size());
        for (auto &t : triples) {
            if (id(t.j, t.k) < 0)
                continue;
            int i = t.i, j = t.j, k = t.k;
            if (!solved(id(j, k))) {
                int v = i;
                i = j;
                j = k;
                k = v;
            } else if (!solved(id(i, k)))
                std::swap(j, k);
            int a = id(i, j), ik = id(i, k), jk = id(j, k);
            if (solved(a) || !solved(ik) || !solved(jk))
                continue;
            ensure(i < j, "edge order");
            R p = weight(ik), q = weight(jk);
            if (p == 0 && q == 0)
                continue;
            R c = total(i, j), b = t.g - root(D[k] - weight(ik ^ 1) - weight(jk ^ 1));
            ensure(b >= -tol && b <= c + tol, "triangle bounds");
            auto valid = [&](R x) {
                R y = c - x;
                if (x < -tol || y < -tol || x > s[i] + tol || y > s[j] + tol || x * x < p - tol ||
                    y * y < q - tol)
                    return false;
                R d = abs(root(x * x - p) + root(y * y - q) - b);
                return d < tol;
            };
            auto take = [&](R x, const std::string &why) {
                ensure(valid(x), "bad triangle " + why);
                assign(a, s[i] - x, why);
            };
            if (abs(b) < tol) {
                take(sqrt(p), "R4_boundary");
                continue;
            }
            if (p == 0 || q == 0) {
                R d = c - b;
                ensure(d > 0, "zero delta");
                R x = (p + q + d * d) / (2 * d);
                take(p > 0 ? x : c - x, "R4_one_sided");
                continue;
            }
            R lambda = c * c - b * b;
            ensure(lambda > 0, "triangle lambda");
            R alpha = c * (lambda + p - q) / lambda;
            R beta = ((lambda + p - q) * (lambda + p - q) + 4 * b * b * p) / (4 * lambda);
            R disc = root(alpha * alpha - 4 * beta);
            R x = (alpha - disc) / 2, y = (alpha + disc) / 2;
            bool px = valid(x), py = valid(y);
            ensure(px || py, "no triangle root");
            if (px != py || abs(x - y) < tol) {
                take(px ? x : y, "R4_unique");
                continue;
            }
            auto &z = cache[a / 2];
            if (!z.active)
                z = {true, alpha, beta};
            else if (abs(z.alpha - alpha) > tol)
                take((z.beta - beta) / (z.alpha - alpha), "R4_two_witnesses");
        }
    }
    void recoverPairs() {
        auto c = census();
        for (const auto &v : c) {
            components.emplace_back(v.size, int(v.cycle.size()));
            if (!v.cycle.empty()) {
                ++stats["odd_components"];
                stats["odd_variables"] += v.size;
                solveOdd(v.cycle, "odd");
            }
        }
        stats["components"] = c.size();
        stats["bipartite_components"] = c.size() - stats["odd_components"];
        stats["after_odd"] = found;
        clocked("odd_components");
        for (;;) {
            ++round;
            int before = found;
            rowRules(false);
            propagate("prop_after_rows");
            for (auto [a, b] : zeros) {
                if (arcs[a].positive && !solved(b))
                    assign(b, 0, "R5");
                if (arcs[b].positive && !solved(a))
                    assign(a, 0, "R5");
            }
            propagate("prop_after_R5");
            triangleRules();
            propagate("prop_after_R4");
            if (found == int(pairs.size()))
                break;
            if (found == before) {
                rowRules(true);
                propagate("prop_after_rows");
                for (auto &v : census())
                    if (!v.cycle.empty() && !solved(v.cycle[0])) {
                        ++stats["new_odd_components"];
                        solveOdd(v.cycle, "R6");
                    }
                if (found == before)
                    break;
            }
        }
        stats["rounds"] = round;
        stats["resolved_edges"] = found;
        stats["unresolved_edges"] = pairs.size() - found;
        clocked("propagation");
    }
};
} // namespace

RecoveredArcs reconstruct(int n, bool directed, Values &oracle) {
    RecoveredArcs edges;
    if (directed) {
        Recovery pass(n, oracle);
        pass.acquire();
        pass.recoverPairs();
        ensure(pass.found == int(pass.pairs.size()), "incomplete directed recovery");
        pass.rowRules(false);
        for (int k = 0; k < int(pass.arcs.size()); ++k) {
            auto &a = pass.arcs[k];
            if (a.positive)
                edges.emplace_back(a.j, a.i, pass.weight(k).convert_to<double>());
        }
    } else {
        std::vector<R> s(n), d(n);
        for (int i = 0; i < n; ++i) {
            s[i] = oracle.value(i);
            d[i] = s[i] * s[i];
        }
        const R tolerance("1e-55");
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j) {
                R c = oracle.value(i, j);
                if (c == s[i] + s[j])
                    continue;
                R x = c == 0 ? R(0) : (c * c + d[i] - d[j]) / (2 * c);
                R z = d[i] - x * x;
                ensure(z > 0 && z < 1 && abs(z - (d[j] - (c - x) * (c - x))) < tolerance,
                       "pair inversion");
                double w = z.convert_to<double>();
                edges.emplace_back(i, j, w);
                edges.emplace_back(j, i, w);
            }
    }
    return edges;
}
