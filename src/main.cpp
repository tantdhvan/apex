#include "apex.hpp"
#include "baselines.hpp"
#include <charconv>
#include <string_view>
#include <unistd.h>

#ifdef REVENUE_BENCHMARK
constexpr auto application = "rm";
#else
constexpr auto application = "mc";
#endif

template <class T> T number(std::string_view token) {
    T result{};
    auto end = token.data() + token.size();
    auto [last, error] = std::from_chars(token.data(), end, result);
    require(error == std::errc{} && last == end, "expected an integer: " + std::string(token));
    return result;
}

int main(int argc, char **argv) {
    try {
        require(argc >= 4 && argc <= 6, "usage: PROGRAM DATASET PCT SEED [METHOD [SET_FILE]]");
        const std::string name = argv[1], method = argc >= 5 ? argv[4] : "APEX";
        int n = name == "email" ? 1005 : name == "facebook" ? 4039 : name == "hepth" ? 9877 : 0;
        require(n > 0, "expected email, facebook or hepth");
        int pct = number<int>(argv[2]);
        auto seed = number<uint64_t>(argv[3]);
        require(pct > 0 && pct < 100, "percentage must lie between 1 and 99");
        const int r = n * std::min(pct, 100 - pct) / 100, k = pct > 50 ? n - r : r;
        const std::string path = "data/" + name;
#ifdef REVENUE_BENCHMARK
        Oracle o = Oracle::load(path, name == "email", pct > 50, n);
        Budget budget;
#else
        Oracle o = Oracle::load(path + ".txt", name == "email", pct > 50, n);
        Budget budget = parameters(method, n, r);
#endif
        require(o.edges == (name == "email"      ? 24929
                            : name == "facebook" ? 88234
                                                 : 25973),
                "unexpected edge count");
        Random rng(seed);
        Set answer;
        Score score = 0;
        bool timed_out = false;
        using Timer = std::chrono::steady_clock;
        std::signal(SIGALRM, [](int) { run_expired = 1; });
        auto start = Timer::now();
        alarm(60);
        try {
#ifdef REVENUE_BENCHMARK
            budget = parameters(method, n, r);
#endif
            answer = method == "APEX" ? apex(o, r, rng, budget, score)
                                      : baseline(method, o, r, rng, budget);
            check_clock();
        } catch (const RunTimeout &) {
            timed_out = true;
        }
        alarm(0);
        double seconds = std::chrono::duration<double>(Timer::now() - start).count();
        timed_out = timed_out || run_expired || seconds >= 60;
        run_expired = 0;
        if (!timed_out) {
            require(answer.size() == size_t(n) && mass(answer) == r, "invalid solution size");
            // Reporting is charged outside the solver timer. MC APEX already has its score.
#ifdef REVENUE_BENCHMARK
            score = o.value(answer, true);
#else
            if (method != "APEX")
                score = o.value(answer);
#endif
            if (argc == 6) {
                std::ofstream file(argv[5]);
                for (int i = 0; i < n; ++i)
                    if (bool(answer[i]) != (pct > 50))
                        file << o.labels[i] << '\n';
                file.close();
                require(bool(file), "could not write the solution");
            }
        }
#ifdef REVENUE_BENCHMARK
        require(o.q.total() == o.calls, "inconsistent query count");
#endif
        // Same column order as results.csv. A timeout has no objective value.
        std::cout << application << ',' << name << ',' << pct << ',' << k << ',' << seed << ','
                  << method << ',' << (timed_out ? "timeout" : "completed") << ',';
        if (!timed_out)
            std::cout << std::setprecision(17) << score;
        std::cout << ',' << o.calls << ',' << std::fixed << std::setprecision(9) << seconds << '\n';
        return timed_out ? 124 : 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
