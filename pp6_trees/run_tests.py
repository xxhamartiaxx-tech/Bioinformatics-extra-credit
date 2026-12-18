#!/usr/bin/env python3
"""Tests for PP6.  python3 run_tests.py"""
import math, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
sys.path.insert(0, os.path.join(here, "..", "pp5_evolution"))
from tree import parse_newick, leaf_distances
from parsimony import fitch_length, assign_ancestors, state_to_seq, informative_sites
from upgma import upgma, kimura_protein, least_squares_lengths, robinson_foulds, rms_difference
from evolve import simulate

fails = 0
def check(name, cond, info=""):
    global fails
    print(("PASS  " if cond else "FAIL  ") + name + ("  " + info if info else ""))
    fails += 0 if cond else 1

# ---------------- Fitch parsimony
seqs = {"a": "A", "b": "A", "c": "T", "d": "T"}
check("Fitch: ((a,b),(c,d)) with AATT needs 1 mutation", fitch_length(parse_newick("((a,b),(c,d));"), seqs) == 1)
check("Fitch: ((a,c),(b,d)) with AATT needs 2 mutations", fitch_length(parse_newick("((a,c),(b,d));"), seqs) == 2)
singleton = {"a": "A", "b": "A", "c": "A", "d": "T"}
lens = {fitch_length(parse_newick(t), singleton) for t in ("((a,b),(c,d));", "((a,c),(b,d));", "((a,d),(b,c));")}
check("a singleton column is uninformative: same length (1) on all three topologies", lens == {1})
check("informative_sites counts AATT but not AAAT", informative_sites({"a": "AA", "b": "AA", "c": "TA", "d": "TT"}) == 1)
three = {"a": "A", "b": "C", "c": "G", "d": "T"}
check("4 different residues on a 4-leaf tree: 3 mutations", fitch_length(parse_newick("((a,b),(c,d));"), three) == 3)

sim = simulate(n_leaves=15, time=100, length=120, seed=21)
sq = dict(zip(sim.names, sim.seqs))
length = fitch_length(sim.tree, sq)
assign_ancestors(sim.tree)
changes = sum(sum(a != b for a, b in zip(state_to_seq(n.state), state_to_seq(n.parent.state)))
              for n in sim.tree.postorder() if n is not sim.tree)
check("pass 2 reconstruction has exactly as many changes as the Fitch length (%d)" % length, changes == length)
leaf_ok = all(state_to_seq(n.state) == sq[n.name] for n in sim.tree.leaves())
check("pass 2 leaf states equal the observed sequences", leaf_ok)
check("Fitch length <= true number of mutations", length <= sim.tree.total_length(), "%d <= %d" % (length, sim.tree.total_length()))

# ---------------- UPGMA
names = ["Human", "Chimp", "Gorilla", "Orang"]
D = [[0, 88, 103, 160], [88, 0, 106, 170], [103, 106, 0, 166], [160, 170, 166, 0]]
t = upgma(names, D, weighted_by_size=False)
nm, R = leaf_distances(t)
d = lambda a, b: R[nm.index(a)][nm.index(b)]        # leaf order in the tree differs from the input order
check("lecture example (equal-weight average): Human-Chimp 88, Human-Gorilla 104.5, Human-Orang 165.5",
      d("Human", "Chimp") == 88 and d("Human", "Gorilla") == 104.5 and d("Human", "Orang") == 165.5)
t2 = upgma(names, D)
check("size-weighted UPGMA gives 165.33 for Human-Orang", abs(leaf_distances(t2)[1][leaf_distances(t2)[0].index("Human")][leaf_distances(t2)[0].index("Orang")] - (160 + 170 + 166) / 3) < 1e-9)
true = parse_newick("(((a:2,b:2):3,c:5):4,(d:4,e:4):5);")        # ultrametric: all leaves 9 from the root
tn, TD = leaf_distances(true)
rec = upgma(tn, TD)
check("UPGMA recovers an ultrametric tree exactly (RF = 0, RMS = 0)",
      robinson_foulds(true, rec) == 0 and rms_difference(tn, TD, *leaf_distances(rec)) < 1e-9)

# ---------------- corrections and least squares
p = 0.5
check("Kimura protein correction at p = 0.5 equals -ln(1-0.5-0.05) = 0.7985",
      abs(kimura_protein([[0, 50], [50, 0]], 100)[0][1] / 100 - (-math.log(0.45))) < 1e-9)
check("Kimura correction is close to p for small p (p = 0.02)", abs(kimura_protein([[0, 2], [2, 0]], 100)[0][1] / 100 - 0.02) < 0.001)
add = parse_newick("((a:1,b:2):3,(c:4,d:5):6);")                    # additive distances from this tree
an, AD = leaf_distances(add)
fit, q = least_squares_lengths(parse_newick("((a,b),(c,d));"), an, AD)
check("least squares recovers an additive tree: Q = 0 and distances reproduced",
      q < 1e-9 and rms_difference(an, AD, *leaf_distances(fit)) < 1e-9, "Q=%.2g" % q)
check("Robinson-Foulds of two different 4-leaf topologies is 1", robinson_foulds(parse_newick("((a,b),(c,d));"), parse_newick("((a,c),(b,d));")) == 1)
print("\n%d failure(s)" % fails)
sys.exit(1 if fails else 0)
