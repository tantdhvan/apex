#pragma once
// A center evaluates the exact cut of a requested set with up to two edits.
// Cached cut and degree sums stay inside the oracle. Every requested value
// counts once, including batched neighborhood and Monte Carlo queries.
class Oracle {
    Ids src, dst, out;
    std::vector<Ids> incident;
    Set last_set;
    int last_cut = -1;
    // All full-set requests share a one-entry cache within this process.
    int cut(const Set &s) {
        if (last_cut >= 0 && s == last_set)
            return last_cut;
        int z = 0;
        for (size_t j = 0; j < src.size(); ++j)
            z += s[src[j]] && !s[dst[j]];
        last_set = s;
        return last_cut = z;
    }
    // A single sampled coordinate only needs its own incident arcs.
    int addition(const Set &s, int i, int base) {
        check_clock();
        ++calls;
        int result = base + out[i];
        for (int j : incident[i])
            result -= s[j];
        return result;
    }

  public:
    Ids labels;
    int n = 0, edges = 0;
    uint64_t calls = 0;
    Oracle(const Ids &vertices, std::vector<std::pair<int, int>> input, bool directed, bool reverse)
        : labels(vertices) {
        std::sort(labels.begin(), labels.end());
        labels.erase(std::unique(labels.begin(), labels.end()), labels.end());
        n = int(labels.size());
        incident.resize(n);
        out.resize(n);
        std::set<std::pair<int, int>> canon;
        for (auto [u, v] : input) {
            if (u == v)
                continue;
            if ((!directed && u > v) || (directed && reverse))
                std::swap(u, v);
            canon.emplace(u, v);
        }
        edges = int(canon.size());
        auto encode = [&](int id) {
            return int(std::lower_bound(labels.begin(), labels.end(), id) - labels.begin());
        };
        auto arc = [&](int u, int v) {
            src.push_back(u);
            dst.push_back(v);
            ++out[u];
            incident[u].push_back(v);
            incident[v].push_back(u);
        };
        for (auto [u, v] : canon) {
            int i = encode(u), j = encode(v);
            arc(i, j);
            if (!directed)
                arc(j, i);
        }
        for (auto &row : incident)
            std::sort(row.begin(), row.end());
    }
    int value(const Set &s) {
        check_clock();
        ++calls;
        return cut(s);
    }
    class Marginal {
        Oracle &oracle;
        Set last;
        int base = 0;

      public:
        explicit Marginal(Oracle &o) : oracle(o) {}
        int operator()(Set &set, int i) {
            check_clock();
            set[i] = 0;
            if (set != last) {
                base = oracle.value(set);
                last = set;
            }
            int next = oracle.addition(set, i, base);
            set[i] = 1;
            return next - base;
        }
    };
    class Center {
        Oracle &o;
        Set s;
        Ids gain;
        int base;
        // One row suffices for a sequence of pairs with a common deletion.
        // Multiplicity is independent of the center and includes reverse arcs.
        Set row;
        int row_id = -1;
        int correction(int i, int j) {
            if (row_id != i) {
                if (row_id < 0)
                    row.resize(o.n);
                else
                    for (int k : o.incident[row_id])
                        row[k] = 0;
                for (int k : o.incident[i])
                    ++row[k];
                row_id = i;
            }
            return row[j];
        }

      public:
        Center(Oracle &graph, const Set &set, int known = -1)
            : o(graph), s(set), gain(o.out), base(known < 0 ? o.cut(s) : known) {
            for (int i = 0; i < o.n; ++i)
                if (s[i])
                    for (int j : o.incident[i])
                        --gain[j];
        }
        // Reuse a previously scored move. The caller owns the acceptance rule.
        void advance(int remove, int add, int known) {
            require((remove >= 0 || add >= 0) && (remove < 0 || s[remove]) && (add < 0 || !s[add]),
                    "invalid cache transition");
            if (remove >= 0) {
                for (int j : o.incident[remove])
                    ++gain[j];
                s[remove] = 0;
            }
            if (add >= 0) {
                for (int j : o.incident[add])
                    --gain[j];
                s[add] = 1;
            }
            base = known;
        }
        int value(int remove = -1, int add = -1) {
            check_clock();
            ++o.calls;
            bool del = remove >= 0 && s[remove], ins = add >= 0 && !s[add];
            int z = base;
            if (del)
                z -= gain[remove];
            if (ins)
                z += gain[add];
            if (del && ins)
                z += correction(remove, add);
            return z;
        }
    };
    static Oracle load(const std::string &file, bool directed, bool reverse, int expected) {
        std::ifstream in(file);
        require(bool(in), "cannot open " + file);
        Ids vertices;
        std::vector<std::pair<int, int>> arcs;
        std::string line;
        while (std::getline(in, line)) {
            if (line.empty() || line.front() == '#')
                continue;
            std::istringstream parts(line);
            int u, v;
            require(bool(parts >> u >> v), "malformed edge");
            vertices.push_back(u);
            vertices.push_back(v);
            arcs.emplace_back(u, v);
        }
        Oracle o(vertices, std::move(arcs), directed, reverse);
        require(o.n == expected, "unexpected SNAP vertex count");
        return o;
    }
};
