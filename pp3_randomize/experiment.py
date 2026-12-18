#!/usr/bin/env python3
"""How wrong is each method?  For k = 1..6, 50 randomizations of the DNA and the
protein test sequences; error = sum over all words of |original count - new count|
(0 = exact).  Prints mean +- sd and the fraction of runs that happened to be exact."""
import os, random, statistics, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "common"))
from bioutil import read_fasta, kmer_counts
from randomize import randomize, METHODS

def l1(a, b, k):
    ca, cb = kmer_counts(a, k), kmer_counts(b, k)
    return sum(abs(ca.get(w, 0) - cb.get(w, 0)) for w in set(ca) | set(cb))

rng = random.Random(2024)
for label, fn in (("DNA (%s nt)", "real_dna.fa"), ("protein (%s aa)", "real_protein.fa")):
    seq = read_fasta(os.path.join(here, "test_data", fn))[0][1]
    print("\n%s" % (label % len(seq)))
    print("%2s %9s | %-22s | %-22s | %-14s" % ("k", "distinct", "sampling-with", "sampling-without", "euler"))
    for k in range(1, 7):
        cells = []
        for m in METHODS:
            errs = [l1(seq, randomize(seq, k, m, rng), k) for _ in range(50)]
            exact = sum(e == 0 for e in errs)
            cells.append("%6.1f +- %5.1f (%2d/50)" % (statistics.mean(errs), statistics.pstdev(errs), exact))
        print("%2d %9d | %s | %s | %s" % (k, len(kmer_counts(seq, k)), cells[0], cells[1], cells[2].replace("      ", "")))
