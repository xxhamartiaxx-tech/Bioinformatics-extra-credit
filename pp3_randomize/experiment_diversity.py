#!/usr/bin/env python3
"""Exact does not mean different.  For the Euler method, how much does the output
differ from the original?  Reports % of positions identical to the original and how
many of 50 runs returned the original sequence unchanged."""
import os, random, statistics, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "common"))
from bioutil import read_fasta
from randomize import euler_randomize
rng = random.Random(77)
for label, fn in (("DNA", "real_dna.fa"), ("protein", "real_protein.fa")):
    seq = read_fasta(os.path.join(here, "test_data", fn))[0][1]
    print(label, len(seq))
    print(" k   % identical to original (mean +- sd)   runs returning the original")
    for k in range(1, 7):
        ident, same = [], 0
        for _ in range(50):
            r = euler_randomize(seq, k, rng)
            ident.append(100.0 * sum(a == b for a, b in zip(seq, r)) / len(seq))
            same += r == seq
        print(" %d   %6.1f +- %4.1f                         %2d/50" % (k, statistics.mean(ident), statistics.pstdev(ident), same))
