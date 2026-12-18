#!/usr/bin/env python3
"""Second, independent check: how well does each model predict HELD-OUT real sequences?
Bits per letter = average -log2 P(letter | previous N letters); lower is better.
Training-set values far below held-out values signal over-fitting."""
import os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "common"))
from bioutil import read_fasta
from markov import MarkovModel, ALPHABETS

for kind, max_order in (("dna", 4), ("protein", 3)):
    rd = lambda f: [s for _, s in read_fasta(os.path.join(here, "test_data", "%s_%s.fa" % (kind, f)))]
    train, testA = rd("train"), rd("testA")
    n_par = lambda N: (len(ALPHABETS[kind]) ** (N + 1))
    print("\n%s: train %d letters, held-out A %d letters" % (kind, sum(map(len, train)), sum(map(len, testA))))
    print("%-7s %12s %12s %12s %16s" % ("order", "parameters", "train bits", "held-out bits", "contexts seen"))
    for N in range(max_order + 1):
        m = MarkovModel(ALPHABETS[kind], N).fit(train)
        print("%-7d %12d %12.4f %12.4f %16d" % (N, n_par(N), m.bits_per_letter(train[:100]),
                                               m.bits_per_letter(testA), len(m.counts[N])))
