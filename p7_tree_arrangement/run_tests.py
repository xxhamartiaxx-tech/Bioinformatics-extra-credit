#!/usr/bin/env python3
"""Tests for P7.  python3 run_tests.py"""
import itertools, os, random, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import numpy as np
from arrange import blosum_distances, compile_tree, leaf_order, adjacent_sum, greedy, genetic_algorithm, optimal, apply_bits
from evolve import simulate
from tree import parse_newick

fails = 0
def check(name, cond, info=""):
    global fails
    print(("PASS  " if cond else "FAIL  ") + name + ("  " + info if info else ""))
    fails += 0 if cond else 1

# distances
D = blosum_distances(["AAAA", "AAAA", "WWWW"])
check("BLOSUM distance of identical sequences is 0", D[0, 1] == 0)
check("distance is symmetric and positive for different sequences", np.allclose(D, D.T) and D[0, 2] > 0, "d(AAAA,WWWW)=%g" % D[0, 2])

# a tiny example by hand: ((a,b),c) with d(a,c)=1, d(b,c)=5, d(a,b)=9: best order b a c? sums: a b c: 9+5; b a c: 9+1; c a b: 1+9 -> 10
Dm = np.array([[0, 9, 1], [9, 0, 5], [1, 5, 0.]])
struct, n_int = compile_tree(parse_newick("((a,b),c);"), {"a": 0, "b": 1, "c": 2})
orders = {tuple(leaf_order(struct, bits)) for bits in itertools.product((0, 1), repeat=n_int)}
check("rotations of ((a,b),c) give exactly the 4 orders abc, bac, cab, cba", orders == {(0, 1, 2), (1, 0, 2), (2, 0, 1), (2, 1, 0)})
check("optimum of the hand example is 10", optimal(struct, Dm) == 10)

# exact DP against brute force on random trees of 9 leaves (2^8 = 256 orders)
rng = random.Random(3)
ok = ok_g = ok_ga = True
for k in range(15):
    sim = simulate(n_leaves=9, time=80, length=60, seed=500 + k)
    leaves = sim.tree.leaves()
    Dk = blosum_distances([l.seq for l in leaves])
    st_, ni = compile_tree(sim.tree, {l.name: i for i, l in enumerate(leaves)})
    brute = min(adjacent_sum(leaf_order(st_, bits), Dk) for bits in itertools.product((0, 1), repeat=ni))
    ok &= abs(optimal(st_, Dk) - brute) < 1e-9
    order, bits = greedy(st_, Dk)
    ok_g &= adjacent_sum(order, Dk) >= brute - 1e-9 and sorted(order) == list(range(9)) and \
            abs(adjacent_sum(leaf_order(st_, bits), Dk) - adjacent_sum(order, Dk)) < 1e-9
    s = min(genetic_algorithm(st_, ni, Dk, rng, pop_size=30, generations=40)[1] for _ in range(3))   # best of 3 runs
    ok_ga &= abs(s - brute) < 1e-9
check("exact DP equals brute force over all 256 rotations (15 random 9-leaf trees)", ok)
check("greedy gives a valid order never better than the optimum; its bits reproduce its order", ok_g)
check("GA (best of 3 short runs) finds the brute-force optimum on all 15 small trees", ok_ga)

# rotation must not change the tree: same leaf set and same pairwise path lengths
from tree import leaf_distances
sim = simulate(n_leaves=20, time=100, length=100, seed=4)
leaves = sim.tree.leaves()
st_, ni = compile_tree(sim.tree, {l.name: i for i, l in enumerate(leaves)})
bits = [rng.randint(0, 1) for _ in range(ni)]
rot = apply_bits(sim.tree, bits)
n1, d1 = leaf_distances(sim.tree); n2, d2 = leaf_distances(rot)
pos = {nm: i for i, nm in enumerate(n2)}
same = all(abs(d1[i][j] - d2[pos[n1[i]]][pos[n1[j]]]) < 1e-9 for i in range(20) for j in range(20))
check("rotating nodes leaves all leaf-to-leaf tree distances unchanged", same)
check("apply_bits order equals leaf_order", [l.name for l in rot.leaves()] == [leaves[i].name for i in leaf_order(st_, bits)])
# GA never worse than elitism guarantee: history is non-increasing
_, _, hist = genetic_algorithm(st_, ni, blosum_distances([l.seq for l in leaves]), rng, 30, 30)
check("GA best-so-far never gets worse (elitism)", all(hist[i + 1] <= hist[i] + 1e-9 for i in range(len(hist) - 1)))
print("\n%d failure(s)" % fails)
sys.exit(1 if fails else 0)
