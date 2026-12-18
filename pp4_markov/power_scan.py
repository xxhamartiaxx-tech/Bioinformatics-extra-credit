#!/usr/bin/env python3
"""How much data does the chi-square test need before a model is rejected?
Repeats the PP4 test for several sample sizes (number of sequences per sample).
Prints the fraction of 200 replicates in which 'same distribution' is rejected (alpha 0.05).
  python3 power_scan.py dna      python3 power_scan.py protein"""
import sys
from evaluate import run

kind = sys.argv[1]
if kind == "dna":
    sizes, max_order, words = [3, 6, 12, 30, 100], 4, [2, 3, 4]
else:
    sizes, max_order, words = [10, 20, 40, 80, 150], 3, [1, 2, 3]
rows = {}
for n in sizes:
    rows[n] = run(kind, max_order, max(words), 200, n, 11, verbose=False)
print("kind=%s: fraction of 200 replicates rejected at alpha=0.05; n = sequences per sample" % kind)
for w in words:
    print("\nword length w=%d" % w)
    print("%-18s" % "compared with real A" + "".join("  n=%-4d" % n for n in sizes))
    for name in rows[sizes[0]]:
        print("%-18s" % name + "".join("  %5.2f " % rows[n][name][w] for n in sizes))
