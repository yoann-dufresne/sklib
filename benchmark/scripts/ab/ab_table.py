#!/usr/bin/env python3
"""Summarize ab.sh output: ab_table.py <reference build> <other build> <times.txt>...

Medians (reference / other), change of the median, range of the per-pass changes, then the median peak
memory when it was recorded. '<--' marks a case where the other build is more than 1 % slower in EVERY
pass, or needs more than 5 % (and 1 MB) more memory.
"""
import sys
from collections import defaultdict
from statistics import geometric_mean, median

ref, new = sys.argv[1:3]
times = defaultdict(lambda: defaultdict(list))
peaks = defaultdict(lambda: defaultdict(list))
for path in sys.argv[3:]:
    with open(path) as fh:
        for line in fh:
            build, dataset, k, op, seconds, *peak = line.split()
            times[dataset, int(k), op][build].append(float(seconds))
            peaks[dataset, int(k), op][build] += map(int, peak)
groups = defaultdict(list)
for (dataset, k, op), t in times.items():
    a, b = t[ref], t[new]
    if not a or not b:
        continue
    passes = [y / x for x, y in zip(a, b)]
    ratio = median(b) / median(a)
    groups[k, op].append(ratio)
    worse = min(passes) > 1.01
    memory = ""
    p, q = peaks[dataset, k, op][ref], peaks[dataset, k, op][new]
    if p and q:
        p, q = median(p) / 1024, median(q) / 1024
        memory = f"  {p:.0f} / {q:.0f} MB"
        worse = worse or (q > 1.05 * p and q > p + 1)
    print(f"{dataset:10} k={k:<3} {op:15} n={len(a)}  {median(a):.4g} / {median(b):.4g} s  {100 * (ratio - 1):+.1f}%"
          f"  [{100 * (min(passes) - 1):+.1f} .. {100 * (max(passes) - 1):+.1f}]{memory}" + ("  <--" if worse else ""))
print("\ngeometric mean over the datasets:")
for (k, op), ratios in sorted(groups.items()):
    print(f"k={k:<3} {op:15} n={len(ratios)}  {100 * (geometric_mean(ratios) - 1):+.1f}%")
