#!/usr/bin/env python3
"""P9 experiments: effect of the training fraction and of equivalence classes.

For every (classes, training fraction) we repeat REPS times: random split, learn on the
training part, score on the held-out part (+ equally many scrambled sequences).
Prints mean +- sd of precision, recall, F1 and regex length, and the most common regex.
Usage: python3 experiment.py [reps]      (default 20, about 3 minutes)
"""
import os, random, statistics as st, sys
from collections import Counter
from regex_motif import make_units, split_by_fold, learn, evaluate, regex_len, DEFAULT_CLASSES

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "common"))
from bioutil import read_fasta

FRACTIONS = [0.01, 0.02, 0.05, 0.1, 0.2, 0.4, 0.8]


def run_cell(seqs, units, fold, reps, seed0):
    """Repeat split / learn / evaluate `reps` times.
    Returns a list of (precision, recall, F1, regex length) and a Counter of the regexes found."""
    rows, regexes = [], Counter()
    for r in range(reps):
        rng = random.Random(seed0 + r)
        train, test = split_by_fold(seqs, fold, rng)
        rx, _ = learn(train, units, rng)
        p, rec, f1 = evaluate(rx, test, rng)
        rows.append((p, rec, f1, regex_len(rx)))
        regexes[rx] += 1
    return rows, regexes


def ms(rows, j):
    v = [r[j] for r in rows]
    return "%.3f+-%.3f" % (st.mean(v), st.stdev(v)) if len(v) > 1 else "%.3f" % v[0]


def main():
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    seqs = [s for _, s in read_fasta(os.path.join(here, "test_data", "walkerA_windows.fa"))]
    print("%d real Walker-A windows, %d columns, %d replicates per cell\n" % (len(seqs), len(seqs[0]), reps))
    for name, classes in (("WITH classes " + DEFAULT_CLASSES, DEFAULT_CLASSES), ("NO classes (single letters)", "none")):
        units = make_units(classes)
        print(name)
        print("%6s %6s | %-13s %-13s %-13s | %-11s | most common regex" % ("frac", "n_train", "precision", "recall", "F1", "length"))
        for fold in FRACTIONS:
            rows, rxs = run_cell(seqs, units, fold, reps, 1000)
            n_train = max(1, int(round(fold * len(seqs))))
            lens = [r[3] for r in rows]
            top, cnt = rxs.most_common(1)[0]
            print("%6.2f %6d | %-13s %-13s %-13s | %4.1f+-%-5.1f | %s (%d/%d)" % (
                fold, n_train, ms(rows, 0), ms(rows, 1), ms(rows, 2),
                st.mean(lens), st.stdev(lens), top, cnt, reps))
        print()


if __name__ == "__main__":
    main()
