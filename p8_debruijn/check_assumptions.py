#!/usr/bin/env python3
"""Two checks behind the numbers used in REPORT.md.  Output: results/check_assumptions.txt

Check 1 - which overlap T makes Lander-Waterman describe a De Bruijn assembler?
    The "true" number of islands is found WITHOUT the assembler: every read is located in the
    genome with str.find, the start positions are sorted, and a new island begins wherever two
    neighbouring reads overlap by fewer than T bases.  We then ask how often the assembler's
    contig count equals the island count for T = k-1 and for T = k.

Check 2 - how good is the 'refined' formula  1 + (N-1)(1-g/M)^N  ?
    It treats the read start positions as continuous.  A direct simulation of the island count
    (random integer start positions, like simulate_reads) shows how far it is off.

Usage: python3 check_assumptions.py
"""
import random
import statistics as st

from debruijn import random_genome, simulate_reads, assemble
from lander_waterman import lw_refined

READ_LEN, K = 100, 25


def islands_from_positions(starts, min_overlap):
    """Islands when two neighbouring reads are joined if they overlap by >= min_overlap bases."""
    starts = sorted(starts)
    return 1 + sum(1 for a, b in zip(starts, starts[1:]) if READ_LEN - (b - a) < min_overlap)


def check_threshold(label, sizes, coverages, trials, seed):
    """Assemble random error-free data sets and count how often the contig number equals
    the island count for T = k-1 and for T = k."""
    rng = random.Random(seed)
    same_k1 = same_k = 0
    for _ in range(trials):
        G, c = rng.choice(sizes), rng.choice(coverages)
        genome = random_genome(G, None, rng)
        reads, _ = simulate_reads(genome, READ_LEN, c, 0.0, rng)
        starts = [genome.find(r) for r in reads]          # ground truth, independent of the assembler
        n_contigs = len(assemble(reads, K))
        same_k1 += n_contigs == islands_from_positions(starts, K - 1)
        same_k += n_contigs == islands_from_positions(starts, K)
    print("%-34s %3d trials: contigs == islands with T=k-1 in %3d, with T=k in %3d" % (label, trials, same_k1, same_k))


def simulated_islands(G, n_reads, trials, rng):
    """Mean and standard error of the island count for random integer start positions."""
    gap_limit = READ_LEN - (K - 1)
    counts = []
    for _ in range(trials):
        starts = sorted(rng.randint(0, G - READ_LEN) for _ in range(n_reads))
        counts.append(1 + sum(1 for a, b in zip(starts, starts[1:]) if b - a > gap_limit))
    return st.mean(counts), st.stdev(counts) / trials ** 0.5


def main():
    print("CHECK 1: assembler contigs vs islands (read length %d, k = %d, no errors, no repeats)" % (READ_LEN, K))
    check_threshold("small genomes 1.5-9 kb, c 0.5-6", [1500, 3000, 6000, 9000], [0.5, 1, 1.5, 2, 3, 4, 6], 300, 2024)
    check_threshold("larger genomes 20-40 kb, c 0.5-3", [20000, 30000, 40000], [0.5, 1, 1.5, 2, 3], 100, 99)
    print("  (T=k fails whenever two neighbouring reads overlap by exactly k-1 bases: the De Bruijn graph joins them, T=k does not.)\n")

    print("CHECK 2: refined formula vs direct simulation of the island count")
    print("%7s %6s %6s | %9s | %16s | %s" % ("G", "cov", "reads", "formula", "simulation (se)", "formula/simulation"))
    rng = random.Random(7)
    for G, c, trials in [(2000, 2, 10000), (2000, 6, 10000), (5000, 3, 10000), (10000, 10, 5000), (50000, 4, 2000), (50000, 10, 2000)]:
        n = round(c * G / READ_LEN)
        f = lw_refined(n, G, READ_LEN, K)
        m, se = simulated_islands(G, n, trials, rng)
        print("%7d %6.1f %6d | %9.3f | %8.3f (%.3f) | %.3f" % (G, c, n, f, m, se, f / m))
    print("  The formula is 1-4% too high: it treats start positions as continuous and ignores that several reads can start at exactly the same position.")


if __name__ == "__main__":
    main()
