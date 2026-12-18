#!/usr/bin/env python3
"""Known-answer tests for P8.  python3 run_tests.py  (exit code 0 = pass)"""
import math, random, sys
from debruijn import (random_genome, simulate_reads, count_kmers, build_graph,
                      trace_contigs, find_connections, assemble)
from lander_waterman import lw_expected_contigs, island_count, lw_refined

fails = 0
def check(name, ok, info=""):
    global fails
    print(("PASS  " if ok else "FAIL  ") + name + ("  " + info if info else ""))
    fails += 0 if ok else 1

rng = random.Random(7)

# 1. genome generator: length and letter frequencies
g = random_genome(200000, {"A": .4, "C": .1, "G": .1, "T": .4}, rng)
fa = g.count("A") / len(g)
check("random_genome length and A frequency ~0.4", len(g) == 200000 and abs(fa - 0.4) < 0.01, "A=%.3f" % fa)

# 2. repeats really occur the requested number of times
g = random_genome(6000, None, random.Random(3), repeat_len=200, repeat_copies=3)
w = {}
for i in range(len(g) - 50 + 1):
    w[g[i:i + 50]] = w.get(g[i:i + 50], 0) + 1
check("3 copies of a 200-bp repeat are present (50-mers inside it occur 3 times)", max(w.values()) == 3 and sum(1 for v in w.values() if v == 3) == 151, "repeated 50-mers=%d" % sum(1 for v in w.values() if v == 3))

# 3. read simulator: count, length, substrings when error-free, error rate when not
g = random_genome(10000, None, rng)
reads, starts = simulate_reads(g, 100, 5, 0.0, rng)
check("read count = coverage*G/read_len", len(reads) == 500)
check("error-free reads are exact substrings", all(g[s:s + 100] == r for r, s in zip(reads, starts)))
reads, starts = simulate_reads(g, 100, 20, 0.02, rng)
mism = sum(a != b for r, s in zip(reads, starts) for a, b in zip(r, g[s:s + 100])) / (len(reads) * 100)
check("observed error rate ~ 0.02", abs(mism - 0.02) < 0.002, "%.4f" % mism)

# 4. error-free, fully covered genome -> exactly one contig equal to the genome
g = random_genome(2000, None, rng)
reads = [g[i:i + 60] for i in range(0, len(g) - 60 + 1, 5)] + [g[-60:]]
c = assemble(reads, 21)
check("full coverage, no repeats: one contig == genome", len(c) == 1 and c[0]["seq"] == g, "contigs=%d" % len(c))

# 5. a repeat longer than k splits the assembly: A R B R C  -> 4 contigs, 4 connections
r = random_genome(100, None, rng)
A, B, C = (random_genome(300, None, rng) for _ in range(3))
g = A + r + B + r + C
reads = [g[i:i + 80] for i in range(0, len(g) - 80 + 1, 4)] + [g[-80:]]
c = assemble(reads, 25)
links = find_connections(c)
lens = sorted(len(x["seq"]) for x in c)
check("A-R-B-R-C gives 4 contigs and 4 connections", len(c) == 4 and len(links) == 4, "contigs=%d links=%d lens=%s" % (len(c), len(links), lens))
def common_suffix(a, b):
    n = 0
    while n < min(len(a), len(b)) and a[-1 - n] == b[-1 - n]:
        n += 1
    return n
def common_prefix(a, b):
    return common_suffix(a[::-1], b[::-1])
# the repeat contig grows by every base the two flanks happen to share
expected = 100 + common_suffix(A, B) + common_prefix(B, C)
check("repeat contig length = |R| + shared flank bases", expected in lens, "expected %d, contig lengths %s" % (expected, lens))

# 6. Lander-Waterman formula, hand-computed value: N=100, c=2, theta=0 -> 100*exp(-2)
check("LW formula N*exp(-c*(1-theta))", abs(lw_expected_contigs(100, 2.0, 0.0) - 100 * math.exp(-2)) < 1e-12)

check("refined LW: one read gives exactly 1 contig; huge genome approaches N*exp(-c(1-theta))", abs(lw_refined(1, 1000, 100, 25) - 1) < 1e-12 and abs(lw_refined(2000, 10**9, 100, 25) - lw_expected_contigs(2000, 2000 * 100 / 10**9, 0.24)) / lw_expected_contigs(2000, 2000 * 100 / 10**9, 0.24) < 0.01)

# 7. island_count on a tiny example: read length 10, k=4 -> overlap >= k-1 = 3 joins reads -> linked if start gap <= 7
check("island_count: read 10, k 4 => linked if start gap <= 7; starts 0,5,12,40 -> 2 islands (0,5,12 | 40)", island_count([0, 5, 12, 40], 10, 4) == 2)
check("island_count: starts 0,5,13 -> gap 8 > 7 -> 2 islands", island_count([0, 5, 13], 10, 4) == 2)
# the assembler agrees with the island count exactly (error-free, random genome): the reason for T = k-1
agree = 0
for _ in range(40):
    g = random_genome(5000, None, rng)
    reads, starts = simulate_reads(g, 100, 3, 0.0, rng)
    agree += len(assemble(reads, 25)) == island_count(starts, 100, 25)
check("error-free assembly: contigs == islands (T = k-1) in all 40 random trials", agree == 40, "%d/40" % agree)

# 8. error filter: a single error creates branches; min_count=2 removes them
g = random_genome(3000, None, rng)
reads = [g[i:i + 100] for i in range(0, 2900 + 1, 10)] * 2
bad = list(reads[5]); bad[50] = "A" if bad[50] != "A" else "C"
reads.append("".join(bad))
n_raw = len(assemble(reads, 25, 1)); n_fil = len(assemble(reads, 25, 2))
check("one sequencing error adds contigs; min_count=2 restores 1 contig", n_raw > 1 and n_fil == 1, "raw=%d filtered=%d" % (n_raw, n_fil))

print("\n%d failure(s)" % fails)
sys.exit(1 if fails else 0)
