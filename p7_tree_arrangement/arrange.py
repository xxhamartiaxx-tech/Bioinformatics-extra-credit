#!/usr/bin/env python3
"""P7 - rotate the internal nodes of a tree so that neighbouring leaves are similar.

A tree can be drawn in many ways: at every internal node the two subtrees can be swapped
("rotated") without changing the tree.  With n leaves there are 2^(n-1) left-to-right
leaf orders.  We look for the one that minimises

        sum over neighbouring leaves (i, i+1) of  d(leaf_i, leaf_i+1)

where d comes from the BLOSUM62 score of the two aligned sequences:
        d(a, b) = (S(a,a) + S(b,b)) / 2 - S(a,b),      S = sum of BLOSUM62 over the columns.

Methods
  original  the order the tree came with
  greedy    bottom-up: at every node pick the way of joining the two (already arranged)
            subtrees that makes the junction distance smallest
  ga        genetic algorithm; a chromosome has one bit per internal node (1 = rotate it)
  optimal   exact dynamic programming (Bar-Joseph et al. 2001) - the best possible answer,
            used as the yardstick for the other two
"""
import argparse
import os
import random
import sys

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "common"))
sys.path.insert(0, os.path.join(here, "..", "pp5_evolution"))
from bioutil import read_fasta_nonempty, write_fasta, read_matrix, find_matrix, AMINO  # noqa: E402
from tree import Node, parse_newick                                           # noqa: E402


# ------------------------------------------------------------------ distances
def blosum_distances(seqs, matrix_name="BLOSUM62"):
    """n x n distance matrix (numpy) from aligned, equal-length sequences."""
    M = read_matrix(find_matrix(matrix_name))
    table = np.array([[M[(a, b)] for b in AMINO] for a in AMINO], dtype=float)
    idx = {a: i for i, a in enumerate(AMINO)}
    codes = np.array([[idx[c] for c in s] for s in seqs])
    n = len(seqs)
    S = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            S[i, j] = S[j, i] = table[codes[i], codes[j]].sum()
    self_score = np.diag(S)
    return (self_score[:, None] + self_score[None, :]) / 2 - S


def adjacent_sum(order, D):
    """Sum of distances between neighbouring leaves in the given order (list of leaf indices)."""
    return float(sum(D[order[k], order[k + 1]] for k in range(len(order) - 1)))


# ------------------------------------------------------------------ tree as nested tuples
def compile_tree(root, index_of):
    """Turn the Node tree into nested tuples for fast evaluation.
    A leaf is its integer index; an internal node is (bit_number, [children...]).
    Returns (structure, number of internal nodes)."""
    count = [0]

    def rec(node):
        if node.is_leaf():
            return index_of[node.name]
        k = count[0]
        count[0] += 1
        return (k, [rec(c) for c in node.children])

    return rec(root), count[0]


def leaf_order(struct, bits):
    """Left-to-right leaf order when every internal node whose bit is 1 is rotated."""
    if isinstance(struct, int):
        return [struct]
    k, kids = struct
    parts = [leaf_order(c, bits) for c in kids]
    if bits[k]:
        parts.reverse()
    out = []
    for p in parts:
        out.extend(p)
    return out


def apply_bits(root, bits):
    """Return a copy of the Node tree with the rotations applied (bits in preorder of internals)."""
    t = root.copy()
    internals = [n for n in t.preorder() if not n.is_leaf()]   # list FIRST: rotating changes the walk order
    for node, bit in zip(internals, bits):
        if bit:
            node.children.reverse()
    return t


# ------------------------------------------------------------------ methods
def greedy(struct, D):
    """Bottom-up greedy arrangement.  Returns (leaf order, bits).

    At each node the two children are already arranged.  We try both orders and both
    orientations (a subtree can be reversed by rotating all of its nodes) and keep the
    junction with the smallest distance between the touching end leaves."""
    n_internal = max_bit(struct) + 1
    bits = [0] * n_internal

    def rec(s):
        """Return the arranged leaf list of subtree s and set the bits inside it."""
        if isinstance(s, int):
            return [s]
        k, kids = s
        A, B = rec(kids[0]), rec(kids[1])
        best = None
        for first_is_a in (True, False):
            X, Y = (A, B) if first_is_a else (B, A)
            for rx in (False, True):
                for ry in (False, True):
                    x = X[::-1] if rx else X
                    y = Y[::-1] if ry else Y
                    cost = D[x[-1], y[0]]
                    if best is None or cost < best[0] - 1e-12:
                        best = (cost, x, y, first_is_a, rx, ry)
        _, x, y, first_is_a, rx, ry = best
        # a subtree reversal is realised by rotating every node inside it: record in `flip`
        if rx:
            flip_subtree(kids[0] if first_is_a else kids[1], bits)
        if ry:
            flip_subtree(kids[1] if first_is_a else kids[0], bits)
        bits[k] = 0 if first_is_a else 1
        return x + y

    order = rec(struct)
    return order, bits


def max_bit(s):
    if isinstance(s, int):
        return -1
    return max([s[0]] + [max_bit(c) for c in s[1]])


def flip_subtree(s, bits):
    """Reverse the leaf order of subtree s by toggling the bit of every internal node in it."""
    if isinstance(s, int):
        return
    bits[s[0]] ^= 1
    for c in s[1]:
        flip_subtree(c, bits)


def genetic_algorithm(struct, n_internal, D, rng, pop_size=60, generations=150, p_cross=0.8, mut_per_chromosome=2.0):
    """Genetic algorithm on the rotation bits.  Returns (best bits, best sum, history of best sums)."""
    def fitness(bits):
        return adjacent_sum(leaf_order(struct, bits), D)

    pm = mut_per_chromosome / n_internal                     # mutation rate per bit (default: 2 flips per chromosome, best in results/ga_mutation_rate.txt)
    pop = [[rng.random() < 0.5 for _ in range(n_internal)] for _ in range(pop_size)]
    pop = [[int(b) for b in c] for c in pop]
    score = [fitness(c) for c in pop]
    history = []
    for _ in range(generations):
        order = sorted(range(pop_size), key=lambda i: score[i])
        new = [pop[order[0]][:], pop[order[1]][:]]           # elitism: keep the two best
        while len(new) < pop_size:
            parents = []
            for _ in range(2):                               # tournament selection (size 3)
                cand = rng.sample(range(pop_size), 3)
                parents.append(pop[min(cand, key=lambda i: score[i])])
            if rng.random() < p_cross:                       # uniform crossover
                child = [parents[rng.random() < 0.5][k] for k in range(n_internal)]
            else:
                child = parents[0][:]
            child = [b ^ 1 if rng.random() < pm else b for b in child]
            new.append(child)
        pop = new
        score = [fitness(c) for c in pop]
        history.append(min(score))
    best = min(range(pop_size), key=lambda i: score[i])
    return pop[best], score[best], history


def optimal(struct, D):
    """Exact optimum by dynamic programming (Bar-Joseph, Gifford, Jaakkola 2001).

    For every subtree and every pair (l, r) of its leaves we store the smallest possible
    cost of an arrangement that starts with leaf l and ends with leaf r.  Two subtrees are
    combined in both orders; the junction costs D[end of first, start of second].
    Returns the minimal sum (the arrangement itself is not needed for the comparison)."""
    def rec(s):
        if isinstance(s, int):
            return {(s, s): 0.0}
        A, B = rec(s[1][0]), rec(s[1][1])
        out = {}
        for (a1, a2), ca in A.items():
            for (b1, b2), cb in B.items():
                c1 = ca + cb + D[a2, b1]                     # A then B: starts a1, ends b2
                if c1 < out.get((a1, b2), 1e18):
                    out[(a1, b2)] = c1
                c2 = ca + cb + D[b2, a1]                     # B then A: starts b1, ends a2
                if c2 < out.get((b1, a2), 1e18):
                    out[(b1, a2)] = c2
        return out
    return min(rec(struct).values())


# ------------------------------------------------------------------ command line
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tree", help="Newick tree (leaf names must match the FASTA names); default: simulate one")
    ap.add_argument("--fasta", help="aligned sequences")
    ap.add_argument("--leaves", type=int, default=50, help="leaves of the simulated tree (default 50)")
    ap.add_argument("--time", type=int, default=100, help="PAM units of the simulated tree")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--generations", type=int, default=150)
    ap.add_argument("--population", type=int, default=60)
    ap.add_argument("--out", help="prefix: writes PREFIX_before.nwk, PREFIX_after.nwk and PREFIX.png")
    a = ap.parse_args(argv)
    rng = random.Random(a.seed)
    if a.tree:
        root = parse_newick(open(a.tree).read())
        recs = dict(read_fasta_nonempty(a.fasta))
        names = [l.name for l in root.leaves()]
        seqs = [recs[n] for n in names]
    else:
        from evolve import simulate
        sim = simulate(n_leaves=a.leaves, time=a.time, length=200, seed=a.seed)
        root, names, seqs = sim.tree, [l.name for l in sim.tree.leaves()], [l.seq for l in sim.tree.leaves()]
    D = blosum_distances(seqs)
    index_of = {nm: i for i, nm in enumerate(names)}
    struct, n_int = compile_tree(root, index_of)
    n = len(names)
    zero = [0] * n_int
    s_orig = adjacent_sum(leaf_order(struct, zero), D)
    g_order, g_bits = greedy(struct, D)
    s_greedy = adjacent_sum(g_order, D)
    ga_bits, s_ga, _ = genetic_algorithm(struct, n_int, D, rng, a.population, a.generations)
    s_opt = optimal(struct, D)
    print("%d leaves, %d internal nodes (BLOSUM62 distances)" % (n, n_int))
    print("sum of neighbouring-leaf distances:")
    print("  original   %9.1f" % s_orig)
    print("  greedy     %9.1f   (%.1f%% lower)" % (s_greedy, 100 * (1 - s_greedy / s_orig)))
    print("  GA         %9.1f   (%.1f%% lower)" % (s_ga, 100 * (1 - s_ga / s_orig)))
    print("  optimal    %9.1f   (%.1f%% lower)" % (s_opt, 100 * (1 - s_opt / s_orig)))
    assert adjacent_sum(leaf_order(struct, g_bits), D) == s_greedy, "greedy bits and order disagree"
    if a.out:
        from draw import draw_before_after
        before, after = apply_bits(root, zero), apply_bits(root, ga_bits)
        # the drawn tree must have exactly the leaf order whose distance sum we report
        assert [l.name for l in after.leaves()] == [names[i] for i in leaf_order(struct, ga_bits)]
        assert abs(adjacent_sum([index_of[l.name] for l in after.leaves()], D) - s_ga) < 1e-6
        open(a.out + "_before.nwk", "w").write(before.newick() + "\n")
        open(a.out + "_after.nwk", "w").write(after.newick() + "\n")
        draw_before_after(before, after, names, D, s_orig, s_ga, a.out + ".png")
        print("wrote %s_before.nwk, %s_after.nwk, %s.png" % (a.out, a.out, a.out))


if __name__ == "__main__":
    main()
