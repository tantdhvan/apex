#pragma once
// Fahrbach, Mirrokni and Zadimoghaddam (ICML 2019), p. 8.
// u -> v has weight w_{v,u}. The complement oracle changes membership only.
#include "recovery.hpp"
inline Vec revenue_rates(const Vec &, const Vec &, int);
class Oracle {
  public:
    struct Arc {
        int node;
        double w;
    };

  private:
    std::vector<std::vector<Arc>> in, out;

  public:
    Ids labels;
    int n, edges = 0;
    const bool reverse, directed;
    struct Accounting {
        uint64_t direct = 0, edits = 0, exchanges = 0, scans = 0, hits = 0, reused = 0,
                 reporting = 0;
        uint64_t single = 0, pair = 0, triple = 0, marginals = 0;
        uint64_t recovery() const { return single + pair + triple; }
        uint64_t total() const { return direct + edits + exchanges + reporting + recovery(); }
    } q;
    struct Progress {
        uint64_t invalid = 0, accepted = 0, rejected = 0, rhs = 0, fallback = 0, refined = 0,
                 lp = 0, moves = 0, digest = 0;
        double recovery_seconds = 0;
        std::string phase = "discrete";
    } progress;
    void bill(uint64_t &counter, uint64_t amount = 1) {
        check_clock();
        counter += amount;
        calls += amount;
    }
    uint64_t calls = 0, gradients = 0, interactions = 0;

  private:
    Set last;
    double last_value = 0;
    // Same f on V minus one, two or three IDs. Keep the scalar reply in
    // MPFR for inversion. The cache is initialized within the timed run.
    class Complement final : public Values {
        Oracle &o;
        std::vector<R> total, root;
        double weight(int v, int u) const {
            const auto &row = o.in[v];
            auto a = std::lower_bound(row.begin(), row.end(), u,
                                      [](const Arc &e, int j) { return e.node < j; });
            return a != row.end() && a->node == u ? a->w : 0.;
        }

      public:
        explicit Complement(Oracle &owner) : o(owner), total(o.n), root(o.n) {
            for (int i = 0; i < o.n; ++i) {
                for (auto e : o.in[i])
                    total[i] += e.w;
                root[i] = sqrt(total[i]);
            }
        }
        R value(int i, int j = -1, int k = -1) override {
            o.bill(k >= 0 ? o.q.triple : j >= 0 ? o.q.pair : o.q.single);
            if (j < 0)
                return root[i];
            if (!o.directed && k < 0) {
                double w = weight(i, j);
                if (!w)
                    return root[i] + root[j];
                return sqrt(total[i] - w) + sqrt(total[j] - w);
            }
            R result = 0;
            for (int v : {i, j, k})
                if (v >= 0) {
                    R t = total[v];
                    for (int u : {i, j, k})
                        if (u >= 0 && u != v)
                            t -= weight(v, u);
                    require(t >= 0, "negative exposure");
                    result += sqrt(t);
                }
            return result;
        }
    };
    // A row sum is an exact long double whenever every incoming weight
    // has 53-bit dyadic units and their total fits the significand.
    // Check once on the timed path. Other rows use canonical summation.
    Set exact;
    void certify() {
        if (!exact.empty())
            return;
        exact.assign(n, 0);
        constexpr int digits = std::numeric_limits<long double>::digits;
        static_assert(digits < 128 && std::numeric_limits<long double>::radix == 2);
        for (int v = 0; v < n; ++v) {
            if (!(v % 1024))
                check_clock();
            unsigned __int128 total = 0;
            bool dyadic = true;
            for (auto [u, w] : in[v]) {
                double scaled = w * 0x1p53;
                uint64_t units = uint64_t(scaled);
                if (double(units) != scaled) {
                    dyadic = false;
                    break;
                }
                total += units;
            }
            exact[v] = dyadic && total <= (static_cast<unsigned __int128>(1) << digits);
        }
    }
    long double exposure(const Set &s, int v) const {
        long double t = 0;
        for (auto [u, w] : in[v])
            if (bool(s[u]) != reverse)
                t += w;
        return t;
    }
    double direct(const Set &s) const {
        long double z = 0;
        for (int v = 0; v < n; ++v)
            if (bool(s[v]) == reverse) {
                long double t = 0;
                for (auto [u, w] : in[v])
                    if (bool(s[u]) != reverse)
                        t += w;
                z += std::sqrt(t);
            }
        return z;
    }

  public:
    Oracle(Ids vertices, std::vector<std::pair<int, int>> arcs, bool directed, bool rev,
           const Vec &weights)
        : labels(std::move(vertices)), reverse(rev), directed(directed) {
        std::sort(labels.begin(), labels.end());
        labels.erase(std::unique(labels.begin(), labels.end()), labels.end());
        n = int(labels.size());
        in.resize(n);
        out.resize(n);
        std::set<std::pair<int, int>> canon;
        auto pos = [&](int u) {
            return int(std::lower_bound(labels.begin(), labels.end(), u) - labels.begin());
        };
        for (auto [i, j] : arcs)
            if (i != j) {
                if (!directed && i > j)
                    std::swap(i, j);
                canon.emplace(i, j);
            }
        require(canon.size() == weights.size(), "edge weight count");
        for (auto [i, j] : canon) {
            int u = pos(i), v = pos(j);
            double w = weights[edges++];
            require(w > 0 && w < 1, "weight outside (0,1)");
            in[v].push_back({u, w});
            out[u].push_back({v, w});
            if (!directed) {
                in[u].push_back({v, w});
                out[v].push_back({u, w});
            }
        }
    }
    static Oracle load(const std::string &file, bool directed, bool rev, int expected) {
        std::ifstream f(file + ".txt"), w(file + ".weights");
        require(f && w, "input files missing");
        Ids ids;
        Vec weights;
        std::vector<std::pair<int, int>> arcs;
        std::string row;
        int i, j;
        double weight;
        while (std::getline(f, row)) {
            if (row.empty() || row[0] == '#')
                continue;
            std::istringstream r(row);
            require(bool(r >> i >> j), "bad arc");
            ids.push_back(i);
            ids.push_back(j);
            arcs.emplace_back(i, j);
        }
        while (w >> weight)
            weights.push_back(weight);
        require(w.eof(), "malformed weight file");
        Oracle o(std::move(ids), std::move(arcs), directed, rev, weights);
        require(o.n == expected, "vertex count");
        return o;
    }
    RecoveredArcs recover() {
        progress.phase = "recovery";
        auto start = Clock::now();
        Complement scalar(*this);
        auto arcs = reconstruct(n, directed, scalar);
        progress.recovery_seconds = std::chrono::duration<double>(Clock::now() - start).count();
        progress.phase = "kernel";
        check_clock();
        return arcs;
    }
    double value(const Set &s, bool report = false) {
        bill(report ? q.reporting : q.direct);
        if (last != s) {
            last = s;
            last_value = direct(s);
        } else
            ++q.hits;
        return last_value;
    }
    // Retain the contribution of each paying customer at the
    // sampled base. Preserve both binary64 endpoint roundings and the
    // one-entry full-value cache even when the base is reused.
    class Marginal {
        Oracle &o;
        Set last;
        double base = 0;
        std::vector<long double> t, root;
        std::vector<std::pair<int, long double>> undo;
        void start(const Set &s) {
            o.bill(o.q.direct);
            o.certify();
            last = s;
            t.resize(o.n);
            root.resize(o.n);
            long double sum = 0;
            for (int v = 0; v < o.n; ++v) {
                if (bool(s[v]) == o.reverse) {
                    t[v] = o.exposure(s, v);
                    root[v] = std::sqrt(t[v]);
                    sum += root[v];
                } else
                    root[v] = 0;
            }
            if (o.last == s)
                ++o.q.hits;
            else {
                o.last = s;
                o.last_value = double(sum);
            }
            base = o.last_value;
        }
        double endpoint(const Set &s, int i) {
            o.bill(o.q.direct);
            if (o.last == s) {
                ++o.q.hits;
                return o.last_value;
            }
            // The toggled vertex itself changes customer status. With
            // complement orientation it now pays, with unchanged inputs.
            long double old = root[i];
            root[i] = o.reverse ? std::sqrt(o.exposure(s, i)) : 0;
            undo.clear();
            for (auto [v, w] : o.out[i])
                if (bool(s[v]) == o.reverse) {
                    undo.emplace_back(v, root[v]);
                    const auto z =
                        o.exact[v] ? (o.reverse ? t[v] - w : t[v] + w) : o.exposure(s, v);
                    root[v] = std::sqrt(z);
                }
            // Same vertex order as direct(), including after a cache hit.
            long double sum = 0;
            for (auto z : root)
                sum += z;
            root[i] = old;
            for (auto [v, z] : undo)
                root[v] = z;
            o.last = s;
            return o.last_value = double(sum);
        }

      public:
        explicit Marginal(Oracle &o) : o(o) {}
        double operator()(Set &s, int i) {
            ++o.q.marginals;
            s[i] = 0;
            if (s != last)
                start(s);
            else
                ++o.q.reused;
            s[i] = 1;
            return endpoint(s, i) - base;
        }
    };
    class Center {
        Oracle &o;
        Set s, selected;
        double base;
        bool fresh = false;
        std::vector<long double> t, root, change;
        Set marked, dirty;
        Ids affected, updates;
        void recompute(int i) {
            long double gain = selected[i] ? root[i] : -root[i];
            for (auto [v, w] : o.out[i])
                if (!selected[v])
                    gain += std::sqrt(selected[i] ? t[v] - w : t[v] + w) - root[v];
            change[i] = gain;
        }
        void update(int i, int j) {
            check_clock();
            o.certify();
            if (marked.empty()) {
                marked.resize(o.n);
                dirty.resize(o.n);
            }
            affected.clear();
            updates.clear();
            auto touch = [&](int v) {
                if (!marked[v]) {
                    marked[v] = 1;
                    affected.push_back(v);
                }
            };
            // A = changed seeds and their receivers. Combine both
            // sides of a swap before updating any root or flip gain.
            for (int u : {i, j})
                if (u >= 0) {
                    selected[u] = s[u] ^ o.reverse;
                    touch(u);
                    for (auto [v, w] : o.out[u]) {
                        touch(v);
                        if (o.exact[v])
                            t[v] += selected[u] ? w : -w;
                    }
                }
            auto invalidate = [&](int u) {
                if (!dirty[u]) {
                    dirty[u] = 1;
                    updates.push_back(u);
                }
            };
            for (int v : affected) {
                if (!o.exact[v])
                    t[v] = o.exposure(s, v);
                root[v] = std::sqrt(t[v]);
                invalidate(v);
                for (auto e : o.in[v])
                    invalidate(e.node);
                marked[v] = 0;
            }
            // Rebuild once per vertex in B = A union N^-(A),
            // in canonical arc order. Never accumulate gain deltas.
            for (int u : updates) {
                recompute(u);
                dirty[u] = 0;
            }
        }
        void refresh() {
            if (fresh)
                return;
            check_clock();
            for (int i = 0; i < o.n; ++i)
                selected[i] = s[i] ^ o.reverse;
            std::fill(t.begin(), t.end(), 0.);
            for (int i = 0; i < o.n; ++i)
                if (selected[i])
                    for (auto [v, w] : o.out[i])
                        t[v] += w;
            for (int i = 0; i < o.n; ++i)
                root[i] = std::sqrt(t[i]);
            for (int i = 0; i < o.n; ++i)
                recompute(i);
            fresh = true;
        }

      public:
        Center(Oracle &oracle, const Set &set, double known = -1)
            : o(oracle), s(set), selected(o.n), base(known < 0 ? o.direct(s) : known), t(o.n),
              root(o.n), change(o.n) {}
        double value(int i = -1, int j = -1) {
            o.bill(o.q.edits);
            bool del = i >= 0 && s[i], add = j >= 0 && !s[j];
            if (!del && !add)
                return base;
            if (del && add) {
                s[i] = 0;
                s[j] = 1;
                double v = o.direct(s);
                s[i] = 1;
                s[j] = 0;
                return v;
            }
            refresh();
            return base + change[del ? i : j];
        }
        void advance(int i, int j, double z) {
            if (i >= 0) {
                require(s[i], "bad deletion");
                s[i] = 0;
            }
            if (j >= 0) {
                require(!s[j], "bad insertion");
                s[j] = 1;
            }
            base = z;
            if (fresh)
                update(i, j);
        }
        // The whole batch consists of two single-flip terms plus nonnegative
        // corrections for endpoints and common receivers, by concavity.
        // Charge each logical exchange. Only corrected pairs and the largest
        // uncorrected sum need to be inspected to find the maximum.
        void exchange(const Ids &inside, const Ids &outside, bool apex, double &best, int &drop,
                      int &take) {
            if (inside.empty() || outside.empty())
                return;
            refresh();
            o.bill(o.q.exchanges, uint64_t(inside.size()) * outside.size());
            ++o.q.scans;
            const double init = best;
            auto argmax = [&](const Ids &a) {
                return *std::max_element(a.begin(), a.end(),
                                         [&](int x, int y) { return change[x] < change[y]; });
            };
            auto consider = [&](int i, int j, long double extra) {
                long double sum = change[i] + change[j];
                double z = double(base + sum + extra);
                if (z <= init || z < best)
                    return;
                if (z == best) {
                    long double prev = change[drop] + change[take];
                    if (apex && sum != prev) {
                        if (sum < prev)
                            return;
                    } else if (apex && change[i] != change[drop]) {
                        if (change[i] < change[drop])
                            return;
                    } else if (i > drop || (i == drop && j >= take))
                        return;
                }
                best = z;
                drop = i;
                take = j;
            };
            consider(argmax(inside), argmax(outside), 0);
            const auto &del = o.reverse ? outside : inside;
            const auto &add = o.reverse ? inside : outside;
            Set eligible(o.n);
            for (int j : add)
                eligible[j] = 1;
            std::vector<long double> corr(o.n);
            Ids touched;
            auto record = [&](int j, long double extra) {
                if (extra <= 0)
                    return;
                if (corr[j] == 0)
                    touched.push_back(j);
                corr[j] += extra;
            };
            // Cache the insertion increment for each eligible incoming arc.
            struct Gain {
                int j;
                double w;
                long double delta;
            };
            std::vector<std::vector<Gain>> inc(o.n);
            for (int v = 0; v < o.n; ++v)
                if (!selected[v] && t[v] > 0)
                    for (auto [j, b] : o.in[v])
                        if (eligible[j])
                            inc[v].push_back({j, b, std::sqrt(t[v] + b) - root[v]});
            for (int i : del) {
                check_clock();
                for (auto [j, b] : o.in[i])
                    if (eligible[j])
                        record(j, std::sqrt(t[i] + b) - root[i]);
                for (auto [v, a] : o.out[i])
                    if (!selected[v]) {
                        long double left = t[v] - a, lroot = std::sqrt(left);
                        if (eligible[v])
                            record(v, root[v] - lroot);
                        for (auto [j, b, delta] : inc[v])
                            record(j, (std::sqrt(left + b) - lroot) - delta);
                    }
                for (int j : touched) {
                    if (o.reverse)
                        consider(j, i, corr[j]);
                    else
                        consider(i, j, corr[j]);
                    corr[j] = 0;
                }
                touched.clear();
            }
        }
    };
};
