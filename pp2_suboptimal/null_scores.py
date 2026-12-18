#!/usr/bin/env python3
"""How big are the scores of alignments with no biology behind them?
Aligns 200 random protein pairs (250 aa vs 60 aa, same sizes as the test case) and
reports the distribution of the best and the 2nd/3rd suboptimal score."""
import os, random, statistics, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from bioutil import read_matrix, find_matrix, AMINO
from suboptimal import suboptimal_alignments
M = read_matrix(find_matrix("BLOSUM62"))
random.seed(99)
cols = [[], [], []]
for _ in range(200):
    a = "".join(random.choice(AMINO) for _ in range(250))
    b = "".join(random.choice(AMINO) for _ in range(60))
    r = suboptimal_alignments(a, b, M, n=3)
    for k in range(3):
        cols[k].append(r[k]["score"] if k < len(r) else 0)
for k, c in enumerate(cols, 1):
    print("alignment %d: mean %.1f  sd %.1f  max %d" % (k, statistics.mean(c), statistics.pstdev(c), max(c)))
