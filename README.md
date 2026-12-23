# APEX — A Portfolio for Exact-Cardinality Submodular Maximization

**Tan D. Tran** · Phenikaa University

This repository accompanies Section 5 of the manuscript. It provides the
[C++17 implementation of APEX](src/apex.hpp) and eight baselines for
Max-Cut (MC) and revenue maximization (RM) with exactly $k$ selected vertices.

## Reproduce the comparisons

Use Python 3 and the 2,700 trials in [results.csv](results.csv) to compare
APEX with Random Greedy or Lee.

```sh
python3 scripts/compare.py
python3 scripts/compare.py lee
```

The script pairs completed trials by network, objective, target and seed.
It reports percentage changes in mean value and query count, and the ratio
of mean solver times (APEX / baseline). Timed-out trials retain query counts
and elapsed times in the CSV but have no objective value.

## Run an experiment

Use GCC on x86-64 Ubuntu, either natively or under WSL. Run the commands
from the repository root.

```sh
sudo apt install build-essential libboost-dev libmpfr-dev libgmp-dev python3
make
python3 scripts/prepare.py
./build/mc email 1 20261211 APEX
./build/rm email 20 20261211 APEX
```

The script verifies the SNAP downloads and generates one fixed RM weight per
arc or undirected edge.

| Network | Dataset ID | RM seed |
| --- | --- | ---: |
| [Email-Eu-core](https://snap.stanford.edu/data/email-Eu-core.html) | `email` | 44027 |
| [Facebook](https://snap.stanford.edu/data/ego-Facebook.html) | `facebook` | 44028 |
| [ca-HepTh](https://snap.stanford.edu/data/ca-HepTh.html) | `hepth` | 44029 |

Both programs accept `DATASET PCT SEED [METHOD [SET_FILE]]` and print one CSV
row matching the header in `results.csv`. The optional file lists the selected
vertex IDs. The MC example selects 10 vertices with a cut of 1,971 in 5,025 queries.

On timeout, both programs print a CSV row with status `timeout` and an empty
objective value, then exit with code `124`. They leave any existing `SET_FILE`
unchanged. Read the file only after a successful run (exit code `0`).

## Experimental protocol

- **Targets** — 1, 5, 10, 15, 20, 30, 40, 50, 60 and 70 percent of the vertices.
- **Runs** — Seeds 20261211–20261215, GCC 8.5.0, one CPU core and a 60-second solver limit.
- **Methods** — `APEX` (default), `lee`, `fadaei`, `random-greedy`,
  `fractional-local` (Vondrák), `bfns-flow`, `bfns-portfolio`, `feldman`
  and `augmented-ad` (augmented AD/BFNS).

APEX works at rank $r=\min\{k,n-k\}$ and uses $\epsilon=0.1$ for calibration.
For $r/n\leq24/125$, it takes $n$ projected ascent steps and compares the
rounded solution with the $r$ vertices of highest singleton value. Otherwise
it uses 32 steps, 8 shared samples per frontier after the initial step and
256 pipage roundings. Theorem 1 does not cover these reduced budgets.

Both branches end with 1-swap search. For MC, at most two arcs join the
exchanged vertices, so the swap gain is at most the sum of the individual
gains plus two. The scan stops when this bound rules out improvement under
the tie rule in Section 4.4. Each requested value counts once, including
cache hits and final scoring.
