#!/usr/bin/env python3
"""PP6.1 - Fitch parsimony on a given tree.

For one alignment column ("site"):
  Pass 1 (leaves -> root): every leaf has the state set {its residue}.  For an internal
      node with children L and R
         if  set(L) AND set(R) is not empty:  set(node) = the intersection        (no mutation needed)
         else:                                 set(node) = the union, length += 1   (one mutation)
  Pass 2 (root -> leaves): pick a residue from the root set; a child takes its parent's
      residue if the child's set contains it, otherwise any residue of its own set.
The tree length is the number of unions, summed over all sites: the fewest mutations that
could explain the alignment on that tree.

Speed trick: the 20 residues are bits of an integer, so intersection is `&`, union is `|`,
and ALL sites are processed together with numpy arrays.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from bioutil import AMINO  # noqa: E402

BIT = {a: 1 << i for i, a in enumerate(AMINO)}


def leaf_sets(seq):
    """One integer per site: the bit of the residue found there."""
    return np.array([BIT[c] for c in seq], dtype=np.int64)


def fitch_length(root, seqs):
    """Parsimony length of the tree `root` for the sequences `seqs` {leaf name: sequence}.

    Also stores the state sets in node.sets (needed by pass 2).  The tree must be binary."""
    total = 0
    for node in root.postorder():
        if node.is_leaf():
            node.sets = leaf_sets(seqs[node.name])
            continue
        assert len(node.children) == 2, "Fitch counting here needs a binary tree"
        a, b = node.children[0].sets, node.children[1].sets
        inter = a & b
        empty = inter == 0                       # sites where the children share no residue
        node.sets = np.where(empty, a | b, inter)
        total += int(empty.sum())
    return total


def assign_ancestors(root):
    """Pass 2.  Call after fitch_length.  Sets node.state (array of bits) for every node."""
    lowest = lambda s: s & -s                   # keeps only the lowest set bit = one residue
    root.state = lowest(root.sets)
    for node in root.preorder():
        if node is root:
            continue
        parent_state = node.parent.state
        ok = (node.sets & parent_state) != 0     # parent's residue allowed in this node?
        node.state = np.where(ok, parent_state, lowest(node.sets))


def state_to_seq(state):
    return "".join(AMINO[int(s).bit_length() - 1] for s in state)


def informative_sites(seqs):
    """Number of columns with at least two residues that each occur at least twice."""
    names = list(seqs)
    count = 0
    for col in zip(*[seqs[n] for n in names]):
        tally = {}
        for c in col:
            tally[c] = tally.get(c, 0) + 1
        if sum(1 for v in tally.values() if v >= 2) >= 2:
            count += 1
    return count
