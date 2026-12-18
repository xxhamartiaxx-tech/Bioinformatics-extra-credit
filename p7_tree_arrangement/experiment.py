#!/usr/bin/env python3
"""P7 replicates: 30 simulated 50-taxon trees at each of two evolutionary distances.
For each tree: original order, mean of 100 random rotations, greedy, GA (population 60,
150 generations) and the exact optimum.  Prints mean +- sd and paired tests."""
import os, random, statistics as st, sys, time
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
from scipy import stats
from arrange import blosum_distances, compile_tree, leaf_order, adjacent_sum, greedy, genetic_algorithm, optimal
from evolve import simulate

reps = int(sys.argv[1]) if len(sys.argv) > 1 else 30
n_leaves = 50
ms = lambda x: "%9.1f +- %6.1f" % (st.mean(x), st.stdev(x))
csv = open(os.path.join(here, "results", "per_tree.csv"), "w")
csv.write("time,tree,original,random_rotation_mean,greedy,ga,optimal\n")
for T in (100, 200):
    cols = {k: [] for k in ("original", "random", "greedy", "ga", "optimal")}
    secs = {"greedy": 0.0, "ga": 0.0, "optimal": 0.0}
    for k in range(reps):
        sim = simulate(n_leaves=n_leaves, time=T, length=200, seed=7000 + 100 * T + k)
        leaves = sim.tree.leaves()
        names = [l.name for l in leaves]
        D = blosum_distances([l.seq for l in leaves])
        struct, n_int = compile_tree(sim.tree, {nm: i for i, nm in enumerate(names)})
        rng = random.Random(k)
        cols["original"].append(adjacent_sum(leaf_order(struct, [0] * n_int), D))
        cols["random"].append(st.mean(adjacent_sum(leaf_order(struct, [rng.randint(0, 1) for _ in range(n_int)]), D)
                                      for _ in range(100)))
        t0 = time.time(); order, _ = greedy(struct, D); secs["greedy"] += time.time() - t0
        cols["greedy"].append(adjacent_sum(order, D))
        t0 = time.time(); _, s, _ = genetic_algorithm(struct, n_int, D, rng); secs["ga"] += time.time() - t0
        cols["ga"].append(s)
        t0 = time.time(); cols["optimal"].append(optimal(struct, D)); secs["optimal"] += time.time() - t0
        csv.write("%d,%d,%.1f,%.1f,%.1f,%.1f,%.1f\n" % (T, k, cols["original"][-1], cols["random"][-1], cols["greedy"][-1],
                                                          cols["ga"][-1], cols["optimal"][-1]))
    print("\n=== %d simulated trees, %d taxa, %d PAM; sum of BLOSUM62 distances between neighbouring leaves ===" % (reps, n_leaves, T))
    for key, label in (("original", "original order"), ("random", "random rotations (mean of 100)"),
                       ("greedy", "greedy"), ("ga", "genetic algorithm"), ("optimal", "exact optimum")):
        gap = [100 * (a / b - 1) for a, b in zip(cols[key], cols["optimal"])]
        red = [100 * (1 - a / b) for a, b in zip(cols[key], cols["original"])]
        print("  %-30s %s   reduction vs original %5.2f%%   above optimum %5.2f%%" % (label, ms(cols[key]), st.mean(red), st.mean(gap)))
    for key in ("greedy", "ga", "optimal"):
        t = stats.ttest_rel(cols["original"], cols[key])
        w = stats.wilcoxon(cols["original"], cols[key])
        print("  original vs %-8s paired t-test p = %.1e   Wilcoxon p = %.1e   (smaller in %d of %d trees)" %
              (key, t.pvalue, w.pvalue, sum(a > b for a, b in zip(cols["original"], cols[key])), reps))
    print("  greedy vs GA            paired t-test p = %.1e   (GA better in %d, equal in %d, worse in %d)" %
          (stats.ttest_rel(cols["greedy"], cols["ga"]).pvalue, sum(g > a + 1e-9 for g, a in zip(cols["greedy"], cols["ga"])),
           sum(abs(g - a) <= 1e-9 for g, a in zip(cols["greedy"], cols["ga"])), sum(g < a - 1e-9 for g, a in zip(cols["greedy"], cols["ga"]))))
    print("  GA reached the exact optimum in %d of %d trees" % (sum(abs(a - b) < 1e-6 for a, b in zip(cols["ga"], cols["optimal"])), reps))
    print("  run time per tree: greedy %.3f s, GA %.2f s, exact DP %.2f s" % tuple(secs[k] / reps for k in ("greedy", "ga", "optimal")))
csv.close()
