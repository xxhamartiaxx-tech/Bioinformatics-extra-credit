#!/usr/bin/env python3
"""Lander-Waterman prediction and the experiments that compare it with the assembler.

Lander-Waterman (1988): N reads of length L from a genome of length G
(coverage c = N*L/G).  Call two reads *overlapping* if they share at least T
bases and let theta = T/L.  The expected number of contigs (islands of
overlapping reads) is

        E[contigs] = N * exp(-c * (1 - theta))

because a read starts a new island when no other read starts in the
window of L-T bases in front of it, which happens with probability
exp(-N*(L-T)/G) = exp(-c(1-theta)).

For a De Bruijn graph (nodes = (k-1)-mers) two reads are joined as soon as
they share a (k-1)-mer, i.e. overlap >= k-1 bases, so T = k-1.  (Checked
independently in check_assumptions.py: with T = k-1 the assembler's contig count equals the
island count in 300 of 300 error-free trials on small genomes and 100 of 100 on 20-40 kb
genomes; with T = k only in 236 of 300 and 20 of 100.)
The prediction therefore counts *islands of reads that overlap by k-1 or more*;
the assembler can only agree with it when
(a) no k-mer occurs twice in the genome (no repeats) and (b) there are no
sequencing errors.  Both conditions are tested below.

Usage:  python3 lander_waterman.py [replicates]
"""
import math
import random
import statistics as st
import sys

from debruijn import random_genome, simulate_reads, assemble


def lw_expected_contigs(n_reads, coverage, theta):
    """N * exp(-c*(1-theta))."""
    return n_reads * math.exp(-coverage * (1.0 - theta))


def lw_refined(n_reads, genome_len, read_len, k):
    """Lander-Waterman with the genome ends taken into account.

    Reads can only start at M = G-L+1 positions.  Sort the N start positions: there is
    always at least one contig, and every one of the N-1 gaps between neighbouring starts
    that is larger than g = L-(k-1) begins another one.  For N uniform points the chance
    that a given gap exceeds g is (1-g/M)^N, so
            E[contigs] = 1 + (N-1) * (1 - g/M)^N .
    This treats the start positions as continuous, so it is an approximation: compared with a
    direct simulation it is 1-4% too high (check_assumptions.py).  For large genomes it is the
    simple formula N*exp(-c(1-theta)); the difference shows when only a few contigs are
    expected (high coverage, short genomes)."""
    g = read_len - (k - 1)
    m = genome_len - read_len + 1
    return 1.0 + (n_reads - 1) * (1.0 - g / m) ** n_reads


def island_count(starts, read_len, k):
    """Number of islands in the *true* read layout (error-free ground truth).

    Sort the start positions; two neighbours overlap by read_len-(s2-s1) bases,
    so they are linked when the overlap is at least T = k-1, i.e. when
    s2-s1 <= read_len-(k-1).  A new island begins at every larger gap."""
    s = sorted(starts)
    gap_limit = read_len - (k - 1)
    return 1 + sum(1 for a, b in zip(s, s[1:]) if b - a > gap_limit)


def one_trial(G, coverage, error, rng, read_len=100, k=25, min_count=1, **genome_kw):
    genome = random_genome(G, None, rng, **genome_kw)
    reads, starts = simulate_reads(genome, read_len, coverage, error, rng)
    contigs = assemble(reads, k, min_count)
    return len(reads), island_count(starts, read_len, k), len(contigs)


def table_no_error(reps, lengths, coverages, read_len=100, k=25):
    """Experiment 1: error-free, no repeats; vary genome length and coverage."""
    theta = (k - 1) / read_len
    rows = []
    for G in lengths:
        for c in coverages:
            rng = random.Random(1000 * G + int(10 * c))
            res = [one_trial(G, c, 0.0, rng, read_len, k) for _ in range(reps)]
            n = res[0][0]
            pred = lw_expected_contigs(n, c, theta)
            isl = [r[1] for r in res]
            obs = [r[2] for r in res]
            ref = lw_refined(n, G, read_len, k)
            rows.append((G, c, n, pred, ref, st.mean(isl), st.mean(obs), st.stdev(obs),
                         st.mean(obs) / pred, st.mean(obs) / ref))
    return rows


def table_errors(reps, G, coverages, errors, read_len=100, k=25):
    """Experiment 2: add substitution errors; also try the min_count=2 filter."""
    theta = (k - 1) / read_len
    rows = []
    for c in coverages:
        for e in errors:
            rng = random.Random(77 + int(1000 * e) + int(10 * c))
            raw = [one_trial(G, c, e, rng, read_len, k, 1) for _ in range(reps)]
            rng = random.Random(77 + int(1000 * e) + int(10 * c))   # same data
            fil = [one_trial(G, c, e, rng, read_len, k, 2) for _ in range(reps)]
            n = raw[0][0]
            pred = lw_expected_contigs(n, c, theta)
            rows.append((c, e, pred, st.mean(r[1] for r in raw), st.mean(r[2] for r in raw),
                         st.mean(r[2] for r in fil)))
    return rows


def table_repeats(reps, G, coverage, repeat_len, copies_list, read_len=100, k=25):
    """Experiment 3: repeats longer than k create extra contigs even at high coverage."""
    theta = (k - 1) / read_len
    rows = []
    for copies in copies_list:
        rng = random.Random(5 + copies)
        res = [one_trial(G, coverage, 0.0, rng, read_len, k, 1,
                         repeat_len=repeat_len, repeat_copies=copies) for _ in range(reps)]
        n = res[0][0]
        rows.append((copies, lw_expected_contigs(n, coverage, theta),
                     st.mean(r[1] for r in res), st.mean(r[2] for r in res)))
    return rows


def main():
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    print("read length 100, k = 25 (T = k-1 = 24, theta = 0.24), %d replicates per cell\n" % reps)

    print("EXPERIMENT 1: no errors, no repeats")
    print("%7s %5s %6s | %8s %8s | %9s %9s %6s | %8s %8s" % ("G", "cov", "reads", "LW", "refined", "true isl.", "observed", "sd", "obs/LW", "obs/ref"))
    for G, c, n, pred, ref, isl, obs, sd, r1, r2 in table_no_error(reps, [2000, 5000, 10000, 20000, 50000], [0.5, 1, 2, 3, 4, 6, 10]):
        print("%7d %5.1f %6d | %8.1f %8.1f | %9.1f %9.1f %6.1f | %8.3f %8.3f" % (G, c, n, pred, ref, isl, obs, sd, r1, r2))

    print("\nEXPERIMENT 2: G=10000, substitution errors (raw = every k-mer kept; filt = k-mers seen once dropped)")
    print("%5s %8s | %8s %9s | %9s %9s | %9s" % ("cov", "err", "LW pred", "true isl.", "raw obs", "raw/pred", "filt obs"))
    for c, e, pred, isl, raw, fil in table_errors(reps, 10000, [2, 5, 10], [0, 0.001, 0.005, 0.01, 0.02]):
        print("%5.0f %8.3f | %8.1f %9.1f | %9.1f %9.2f | %9.1f" % (c, e, pred, isl, raw, raw / pred, fil))

    print("\nEXPERIMENT 3: G=10000, coverage 10, no errors, a 200-bp repeat in n copies")
    print("%7s | %8s %9s | %9s" % ("copies", "LW pred", "true isl.", "observed"))
    for copies, pred, isl, obs in table_repeats(reps, 10000, 10, 200, [0, 2, 3, 5]):
        print("%7d | %8.2f %9.2f | %9.2f" % (copies, pred, isl, obs))


if __name__ == "__main__":
    main()
