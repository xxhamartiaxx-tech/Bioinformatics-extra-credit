#!/usr/bin/env python3
"""PP6.2 - UPGMA trees from a distance matrix, distance corrections and least-squares
(Fitch-Margoliash criterion) branch lengths.

UPGMA  = repeat: find the two closest clusters, join them under a new node whose height
         is half their distance, and replace them by one cluster whose distance to every other
         cluster is the average of the two old distances (weighted by the number of
         sequences in each cluster; weighted=False gives the equal-weight WPGMA used in the
         lecture's four-primate example).
"""
import math
import os
import sys

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "pp5_evolution"))
from tree import Node, leaf_distances  # noqa: E402


def upgma(names, D, weighted_by_size=True):
    """Return the UPGMA tree (rooted, branch lengths = height differences)."""
    n = len(names)
    clusters = {}                                   # id -> (node, size)
    for i, nm in enumerate(names):
        leaf = Node(nm)
        leaf.height = 0.0
        clusters[i] = (leaf, 1)
    dist = {}
    for i in range(n):
        for j in range(i + 1, n):
            dist[(i, j)] = float(D[i][j])
    next_id = n
    while len(clusters) > 1:
        (a, b), d = min(dist.items(), key=lambda kv: kv[1])     # closest pair
        node_a, size_a = clusters.pop(a)
        node_b, size_b = clusters.pop(b)
        parent = Node()
        parent.height = d / 2.0
        for child in (node_a, node_b):
            child.length = parent.height - child.height
            parent.add(child)
        # distances from the new cluster to every remaining cluster
        new_d = {}
        for c in clusters:
            dac = dist.pop((min(a, c), max(a, c)))
            dbc = dist.pop((min(b, c), max(b, c)))
            if weighted_by_size:
                new_d[c] = (size_a * dac + size_b * dbc) / (size_a + size_b)
            else:
                new_d[c] = (dac + dbc) / 2.0
        del dist[(a, b)]
        for c, v in new_d.items():
            dist[(c, next_id)] = v
        clusters[next_id] = (parent, size_a + size_b)
        next_id += 1
    root = next(iter(clusters.values()))[0]
    root.length = 0.0
    return root


def kimura_protein(counts, L):
    """Kimura's protein correction  K = -ln(1 - p - 0.2 p^2)  (p = fraction of differing sites).
    Takes and returns distances as numbers of substitutions (K * L).  p is capped at 0.85,
    where the formula diverges."""
    n = len(counts)
    out = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i != j:
                p = min(counts[i][j] / L, 0.85)
                out[i][j] = -math.log(1 - p - 0.2 * p * p) * L
    return out


def least_squares_lengths(tree, names, D, fm_weights=False):
    """Set the branch lengths of (a copy of) `tree` to minimise
         Q = sum over leaf pairs of  w * (D_ij - d_ij)^2 ,
    d_ij = sum of the branch lengths on the path between leaves i and j.
    This is the Fitch-Margoliash criterion; w = 1 (as in the lecture's Q) or w = 1/D^2
    (the original FM weighting) with fm_weights=True.  Negative lengths are set to 0.
    Returns (new tree, sum of squares Q)."""
    t = tree.copy()
    leaves = t.leaves()
    index = {l.name: k for k, l in enumerate(leaves)}
    edges = [nd for nd in t.preorder() if nd is not t]
    col = {nd: k for k, nd in enumerate(edges)}
    def up(leaf):                                  # branches from the leaf to the root
        s, nd = set(), leaf
        while nd.parent is not None:
            s.add(nd)
            nd = nd.parent
        return s
    paths = [up(l) for l in leaves]
    rows, y, w = [], [], []
    pos = {nm: k for k, nm in enumerate(names)}
    for i in range(len(leaves)):
        for j in range(i + 1, len(leaves)):
            row = np.zeros(len(edges))
            for e in paths[i] ^ paths[j]:         # edges on the path = symmetric difference
                row[col[e]] = 1.0
            d = D[pos[leaves[i].name]][pos[leaves[j].name]]
            rows.append(row)
            y.append(d)
            w.append(1.0 / max(d, 1.0) ** 2 if fm_weights else 1.0)
    A, y, w = np.array(rows), np.array(y), np.sqrt(np.array(w))
    sol, *_ = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)
    for nd, v in zip(edges, sol):
        nd.length = max(0.0, float(v))
    fitted = A @ np.array([nd.length for nd in edges])
    return t, float(np.sum((y - fitted) ** 2))


def clades(tree):
    """Set of leaf-name sets below every internal node except the root."""
    out = set()
    for nd in tree.postorder():
        if nd is not tree and not nd.is_leaf():
            out.add(frozenset(l.name for l in nd.leaves()))
    return out


def robinson_foulds(t1, t2):
    """Normalised Robinson-Foulds distance of two rooted trees on the same leaves:
    0 = identical topology, 1 = no clade in common."""
    a, b = clades(t1), clades(t2)
    return len(a ^ b) / max(1, len(a) + len(b))


def rms_difference(names1, D1, names2, D2):
    """Root-mean-square difference between two distance matrices (matched by name)."""
    pos2 = {nm: k for k, nm in enumerate(names2)}
    s, n = 0.0, 0
    for i in range(len(names1)):
        for j in range(i + 1, len(names1)):
            s += (D1[i][j] - D2[pos2[names1[i]]][pos2[names1[j]]]) ** 2
            n += 1
    return math.sqrt(s / n)
