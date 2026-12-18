#!/usr/bin/env python3
"""PP5 - simulate a protein family evolving along a known tree.

How the simulation works
------------------------
Time is counted in steps of 1 PAM, i.e. one step changes on average 1 % of the residues.
A run of T steps therefore means "T % true mutations" along a root-to-tip path.

1. TREE SKELETON.  Start with one lineage.  Each lineage waits a random time and then
   either SPECIATES (it is replaced by two daughter lineages) or goes EXTINCT.
   After T steps the lineages that are still alive are the leaves.  The speciation
   rate is chosen so that about N leaves are expected, and the run is repeated until
   EXACTLY N leaves are alive.
   Waiting times: 'geometric' = constant probability per step (the simple model asked for),
   'gamma' or 'normal' = the bonus models in which events follow a distribution.
2. PRUNING.  Extinct lineages are removed and the nodes left with a single child are
   merged.  What remains is the true tree of the survivors.
3. SEQUENCES.  The root sequence is copied down the tree.  On a branch lasting d steps
   every site mutates according to the PAM1 matrix (see pam_model.py).  Every single
   substitution event is counted, so the branch length is the TRUE number of mutations
   (including ones later overwritten or reversed).  No indels, so the leaves are already
   a multiple alignment.

Outputs (with --out PREFIX): PREFIX.fasta (alignment), PREFIX.nwk (true tree, branch
lengths = true mutation counts), PREFIX.tsv (n x n table: true mutations above the
diagonal, observed differences below it).
"""
import argparse
import bisect
import math
import os
import random
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
sys.path.insert(0, os.path.join(here, "..", "common"))
from bioutil import read_fasta_nonempty, write_fasta, AMINO  # noqa: E402
from pam_model import PamModel, DAYHOFF_FREQ        # noqa: E402
from tree import Node, leaf_distances                # noqa: E402

_MODEL = None


def pam_tables():
    """Build the PAM1 model once and keep the simulation tables."""
    global _MODEL
    if _MODEL is None:
        change, cum = PamModel().step_tables()
        log_stay = {a: math.log1p(-change[a]) for a in AMINO}    # log(1 - c_a)
        _MODEL = (log_stay, cum)
    return _MODEL


# ---------------------------------------------------------------- step 1: tree
def draw_wait(mean, rng, dist, shape):
    """Random waiting time in whole steps (>= 1) with the given mean."""
    if mean == math.inf:
        return math.inf
    if dist == "geometric":                       # constant probability p = 1/mean per step
        p = min(1.0, 1.0 / mean)
        if p >= 1.0:
            return 1
        return 1 + int(math.log(1.0 - rng.random()) / math.log1p(-p))
    if dist == "gamma":                           # shape k, scale mean/k
        return max(1, round(rng.gammavariate(shape, mean / shape)))
    if dist == "normal":                          # shape is used as 1/cv here
        return max(1, round(rng.normalvariate(mean, mean / shape)))
    raise ValueError(dist)


def grow_tree(T, n_leaves, ext_ratio, rng, dist="geometric", shape=3.0, max_tries=200000):
    """Birth-death skeleton; repeat until exactly n_leaves lineages survive to time T."""
    # expected survivors = exp((speciation rate - extinction rate) * T) = n_leaves
    spec_rate = math.log(n_leaves) / (T * (1.0 - ext_ratio))
    mean_spec = 1.0 / spec_rate
    mean_ext = mean_spec / ext_ratio if ext_ratio > 0 else math.inf
    for attempt in range(1, max_tries + 1):
        root = Node()
        root.start, root.extinct = 0, False
        todo, survivors, nodes = [root], 0, 1
        while todo and survivors <= n_leaves and nodes < 60 * n_leaves:
            node = todo.pop()
            t_spec = node.start + draw_wait(mean_spec, rng, dist, shape)
            t_ext = node.start + draw_wait(mean_ext, rng, dist, shape)
            t_event = min(t_spec, t_ext)
            if t_event >= T:                       # nothing happens before the end: a leaf
                node.end = T
                survivors += 1
            elif t_spec <= t_ext:                  # speciation: two daughters
                node.end = t_spec
                for _ in range(2):
                    d = node.add(Node())
                    d.start, d.extinct = t_spec, False
                    todo.append(d)
                nodes += 2
            else:                                  # extinction
                node.end, node.extinct = t_ext, True
            node.time = node.end - node.start
        if not todo and survivors == n_leaves:
            return root, attempt
    raise RuntimeError("could not grow a tree with %d leaves; change the parameters" % n_leaves)


# ---------------------------------------------------------------- step 2: prune
def prune(node):
    """Copy of the tree without extinct lineages and without single-child nodes.
    The `time` of a merged branch is the sum of the merged times.  Returns None if
    nothing below `node` survived."""
    if node.is_leaf():
        if node.extinct:
            return None
        leaf = Node()
        leaf.time = node.time
        return leaf
    kids = [k for k in (prune(c) for c in node.children) if k is not None]
    if not kids:
        return None
    if len(kids) == 1:                             # unary node: merge with its only child
        kids[0].time += node.time
        return kids[0]
    new = Node(children=kids)
    new.time = node.time
    return new


# ---------------------------------------------------------------- step 3: sequences
def mutate(seq, steps, rng):
    """Apply `steps` PAM steps to `seq`.  Returns (new sequence, number of mutations).

    For each site we jump from mutation to mutation: the waiting time (in steps) until
    the next change of residue a is geometric with success probability c_a."""
    log_stay, cum = pam_tables()
    out = list(seq)
    count = 0
    for i, a in enumerate(seq):
        t = 0
        while True:
            t += 1 + int(math.log(1.0 - rng.random()) / log_stay[a])
            if t > steps:
                break
            a = AMINO[min(19, bisect.bisect_right(cum[a], rng.random()))]
            count += 1
        out[i] = a
    return "".join(out), count


def evolve_sequences(root, root_seq, rng):
    """Fill node.seq and node.length (= true mutations on the branch above)."""
    for node in root.preorder():
        parent_seq = root_seq if node is root else node.parent.seq
        node.seq, node.length = mutate(parent_seq, node.time, rng)


def random_protein(length, rng):
    return "".join(rng.choices(AMINO, [DAYHOFF_FREQ[a] for a in AMINO], k=length))


# ---------------------------------------------------------------- whole simulation
class Simulation:
    pass


def simulate(n_leaves=20, time=100, length=300, ext_ratio=0.3, seed=None, root_seq=None,
             dist="geometric", shape=3.0):
    """Run PP5 once.  Returns a Simulation with
         tree      pruned true tree (branch length = true mutations), root.length = 0
         names     leaf names S01, S02, ...
         seqs      leaf sequences (aligned)
         true      n x n true mutation counts along the tree path
         observed  n x n numbers of differing positions
         attempts  how many skeletons were tried"""
    rng = random.Random(seed)
    full, attempts = grow_tree(time, n_leaves, ext_ratio, rng, dist, shape)
    tree = prune(full)
    seq0 = root_seq if root_seq else random_protein(length, rng)
    evolve_sequences(tree, seq0, rng)
    stem = tree.length                    # mutations between the original ancestor and the MRCA
    tree.length = 0.0                     # the reported tree starts at the MRCA
    leaves = tree.leaves()
    for k, leaf in enumerate(leaves, 1):
        leaf.name = "S%02d" % k
    names, true = leaf_distances(tree)
    seqs = [l.seq for l in leaves]
    n = len(seqs)
    obs = [[sum(a != b for a, b in zip(seqs[i], seqs[j])) for j in range(n)] for i in range(n)]
    sim = Simulation()
    sim.tree, sim.names, sim.seqs, sim.true, sim.observed = tree, names, seqs, true, obs
    sim.attempts, sim.stem, sim.root_seq = attempts, stem, seq0
    sim.params = dict(n_leaves=n_leaves, time=time, length=len(seq0), ext_ratio=ext_ratio, dist=dist)
    return sim


def format_tables(sim):
    """Text table: true mutations in the upper triangle, observed differences in the lower."""
    n = len(sim.names)
    lines = ["True mutations (upper triangle) and observed differences (lower triangle):",
             "     " + "".join("%4s" % nm[1:] for nm in sim.names)]
    for i in range(n):
        row = "%-4s " % sim.names[i]
        for j in range(n):
            row += "%4s" % ("." if i == j else (int(sim.true[i][j]) if j > i else sim.observed[i][j]))
        lines.append(row)
    return "\n".join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--leaves", type=int, default=20, help="number of leaf sequences")
    ap.add_argument("--time", type=float, default=100, help="total evolution time = %% true mutations per site (PAM units, whole number)")
    ap.add_argument("--length", type=int, default=300, help="length of the random root protein (>= 100)")
    ap.add_argument("--root", help="FASTA file with the root protein instead of a random one")
    ap.add_argument("--extinction", type=float, default=0.3, help="extinction rate / speciation rate (0 = none)")
    ap.add_argument("--dist", choices=["geometric", "gamma", "normal"], default="geometric",
                    help="distribution of waiting times between events (geometric = constant probability)")
    ap.add_argument("--shape", type=float, default=3.0, help="gamma shape, or 1/cv for the normal")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", help="prefix for the output files (.fasta .nwk .tsv)")
    a = ap.parse_args(argv)
    if a.leaves < 2:
        ap.error("--leaves must be at least 2")
    if a.time < 1:
        ap.error("--time must be at least 1 (PAM units, a whole number)")
    root_seq = read_fasta_nonempty(a.root)[0][1].replace("*", "") if a.root else None
    if root_seq is None and a.length < 100:
        sys.exit("the root protein must have at least 100 residues")
    if root_seq is not None:
        bad = sorted(set(root_seq) - set(AMINO))
        if bad:
            sys.exit("error: the root protein contains letters that are not amino acids: " + " ".join(bad))
        if len(root_seq) < 100:
            sys.stderr.write("warning: the root protein has only %d residues (the assignment asks for at least 100)\n" % len(root_seq))
    sim = simulate(a.leaves, int(a.time), a.length, a.extinction, a.seed, root_seq, a.dist, a.shape)
    print("Simulated %d leaves, %d PAM of evolution, root length %d, %s waiting times (%d skeleton tries)" %
          (a.leaves, a.time, len(sim.root_seq), a.dist, sim.attempts))
    print("True tree length (total mutations on all branches): %d" % sim.tree.total_length())
    print("\nAlignment:")
    for nm, s in zip(sim.names, sim.seqs):
        print(">%s\n%s" % (nm, s))
    print("\nNewick:\n" + sim.tree.newick())
    print("\n" + format_tables(sim))
    if a.out:
        write_fasta(list(zip(sim.names, sim.seqs)), a.out + ".fasta")
        open(a.out + ".nwk", "w").write(sim.tree.newick() + "\n")
        with open(a.out + ".tsv", "w") as fh:
            fh.write("# true mutations (upper) / observed differences (lower)\nname\t" + "\t".join(sim.names) + "\n")
            for i, nm in enumerate(sim.names):
                fh.write(nm + "\t" + "\t".join("0" if i == j else str(int(sim.true[i][j]) if j > i else sim.observed[i][j])
                                                for j in range(len(sim.names))) + "\n")


if __name__ == "__main__":
    main()
