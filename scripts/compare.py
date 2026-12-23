#!/usr/bin/env python3
"""Reproduce the matched comparisons in Section 5.3 from the recorded trials."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path
from statistics import mean


def main():
    path = Path(__file__).resolve().parents[1] / "results.csv"
    with path.open(encoding="utf-8", newline="") as source:
        rows = list(csv.DictReader(source))
    methods = sorted({row["method"] for row in rows} - {"APEX"})
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", nargs="?", choices=methods, default="random-greedy")
    baseline = parser.parse_args().baseline

    groups = defaultdict(lambda: defaultdict(dict))
    for row in rows:
        trials = groups[row["application"], row["dataset"]]
        if row["status"] == "completed" and row["method"] in ("APEX", baseline):
            trials[row["method"]][row["pct"], row["seed"]] = row

    print(f"APEX / {baseline} on matched completions")
    print(f"{'App':4} {'Network':10} {'Pairs':>5} {'Value':>10} {'Queries':>10} {'Time':>10}")
    for (app, name), runs in sorted(groups.items()):
        apex, other = runs["APEX"], runs[baseline]
        pairs = sorted(apex.keys() & other.keys())

        def ratio(metric):
            return mean(float(apex[key][metric]) for key in pairs) / mean(
                float(other[key][metric]) for key in pairs
            )

        print(f"{app:4} {name:10} {len(pairs):5}", end=" ")
        if pairs:
            print(f"{ratio('value') - 1:+10.3%} {ratio('total_queries') - 1:+10.2%} "
                  f"{ratio('seconds'):9.2f}x")
        else:
            print(f"{'--':>10} {'--':>10} {'--':>10}")


if __name__ == "__main__":
    main()
