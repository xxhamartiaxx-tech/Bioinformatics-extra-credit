#!/usr/bin/env python3
"""PP6 - compare estimated with true trees for 50 simulated families at 50, 100 and 200 % evolution.

Part 1 (parsimony): tree length by Fitch counting on the TRUE topology vs the true number of mutations.
Part 2 (UPGMA): trees built from the OBSERVED differences; compare tree length and distances with the truth.
  variants: raw counts, Kimura-corrected counts, each with UPGMA branch lengths or least-squares
  (Fitch-Margoliash criterion) branch lengths on the UPGMA topology.
Usage: python3 experiment.py [n_trees=50] [leaves=20]
"""
import os, statistics as st, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
sys.path.insert(0, os.path.join(here, "..", "pp5_evolution"))
from scipy import stats
from evolve import simulate
from tree import leaf_distances
from parsimony import fitch_length, assign_ancestors, state_to_seq
from upgma import upgma, kimura_protein, least_squares_lengths, robinson_foulds, rms_difference

n_trees = int(sys.argv[1]) if len(sys.argv) > 1 else 50
n_leaves = int(sys.argv[2]) if len(sys.argv) > 2 else 20
L = 300
times = (50, 100, 200)
ms = lambda x: "%8.1f +- %5.1f" % (st.mean(x), st.stdev(x))

R = {T: {k: [] for k in ("true_len", "fitch", "fitch_upgma", "anc_acc", "len_raw", "len_cor", "len_raw_ls",
                         "len_cor_ls", "rms_raw", "rms_cor", "rms_raw_ls", "rms_cor_ls", "rf_raw", "rf_cor")}
     for T in times}
csv = open(os.path.join(here, "results", "per_tree.csv"), "w")
csv.write("time,tree,true_length,fitch_length,upgma_raw_length,upgma_cor_length,rms_raw,rms_cor\n")
for T in times:
    for k in range(n_trees):
        sim = simulate(n_leaves=n_leaves, time=T, length=L, seed=T * 1000 + k)
        r = R[T]
        seqs = dict(zip(sim.names, sim.seqs))
        # ---- part 1: parsimony on the true topology
        r["true_len"].append(sim.tree.total_length())
        r["fitch"].append(fitch_length(sim.tree, seqs))
        assign_ancestors(sim.tree)
        internal = [n for n in sim.tree.postorder() if not n.is_leaf()]
        ok = sum(sum(a == b for a, b in zip(state_to_seq(n.state), n.seq)) for n in internal)
        r["anc_acc"].append(ok / (len(internal) * L))
        # ---- part 2: UPGMA
        cor = kimura_protein(sim.observed, L)
        t_raw, t_cor = upgma(sim.names, sim.observed), upgma(sim.names, cor)
        r["fitch_upgma"].append(fitch_length(t_raw, seqs))
        ls_raw, _ = least_squares_lengths(t_raw, sim.names, sim.observed)
        ls_cor, _ = least_squares_lengths(t_cor, sim.names, cor)
        for key, tr in (("raw", t_raw), ("cor", t_cor), ("raw_ls", ls_raw), ("cor_ls", ls_cor)):
            names, D = leaf_distances(tr)
            r["len_" + key].append(tr.total_length())
            r["rms_" + key].append(rms_difference(sim.names, sim.true, names, D))
        r["rf_raw"].append(robinson_foulds(sim.tree, t_raw))
        r["rf_cor"].append(robinson_foulds(sim.tree, t_cor))
        csv.write("%d,%d,%d,%d,%.1f,%.1f,%.2f,%.2f\n" % (T, k, r["true_len"][-1], r["fitch"][-1], r["len_raw"][-1],
                                                           r["len_cor"][-1], r["rms_raw"][-1], r["rms_cor"][-1]))
csv.close()

print("%d simulated families per time, %d leaves, %d residues\n" % (n_trees, n_leaves, L))
print("PART 1  Fitch parsimony length of the TRUE topology (mean +- sd over trees)")
print("%5s %17s %17s %17s %10s %12s %12s" % ("PAM", "true length", "Fitch length", "true - Fitch", "t-test p", "relative", "anc. states"))
rel = {}
for T in times:
    r = R[T]
    diff = [a - b for a, b in zip(r["true_len"], r["fitch"])]
    rel[T] = [d / a for d, a in zip(diff, r["true_len"])]
    print("%5d %s %s %s %10.1e %11.1f%% %11.1f%%" % (T, ms(r["true_len"]), ms(r["fitch"]), ms(diff),
          stats.ttest_1samp(diff, 0).pvalue, 100 * st.mean(rel[T]), 100 * st.mean(r["anc_acc"])))
print("  relative error differs between times: ANOVA p = %.1e, Kruskal-Wallis p = %.1e" %
      (stats.f_oneway(*rel.values()).pvalue, stats.kruskal(*rel.values()).pvalue))
print("  parsimony length of the UPGMA topology (raw counts), mean: " +
      ", ".join("%d PAM: %.0f" % (T, st.mean(R[T]["fitch_upgma"])) for T in times))

print("\nPART 2  UPGMA trees from observed differences")
print("tree length (sum of branch lengths) and RMS difference between true and tree pair distances (mean +- sd)")
labels = (("raw", "UPGMA raw counts"), ("cor", "UPGMA Kimura-corrected"),
          ("raw_ls", "raw + least-squares lengths"), ("cor_ls", "corrected + least-squares lengths"))
for T in times:
    r = R[T]
    print("\n%d PAM   true tree length %s" % (T, ms(r["true_len"])))
    print("  %-34s %17s %17s %17s" % ("method", "tree length", "true - estimated", "RMS distance diff."))
    for key, label in labels:
        diff = [a - b for a, b in zip(r["true_len"], r["len_" + key])]
        print("  %-34s %s %s %s" % (label, ms(r["len_" + key]), ms(diff), ms(r["rms_" + key])))
    print("  topology: normalised Robinson-Foulds distance to the true tree: raw %.2f +- %.2f, corrected %.2f +- %.2f" %
          (st.mean(r["rf_raw"]), st.stdev(r["rf_raw"]), st.mean(r["rf_cor"]), st.stdev(r["rf_cor"])))
print("\nIs the UPGMA tree length significantly different from the true length? (paired t-test, p value)")
print("%5s %12s %12s %12s %12s" % ("PAM", "raw", "corrected", "raw + LS", "corr. + LS"))
for T in times:
    r = R[T]
    print("%5d " % T + " ".join("%12.1e" % stats.ttest_rel(r["true_len"], r["len_" + k]).pvalue for k in ("raw", "cor", "raw_ls", "cor_ls")))
print("\nDo the RMS errors depend on the time?  Kruskal-Wallis across 50/100/200 PAM: raw p = %.1e, corrected p = %.1e" %
      (stats.kruskal(*[R[T]["rms_raw"] for T in times]).pvalue, stats.kruskal(*[R[T]["rms_cor"] for T in times]).pvalue))
print("Raw vs corrected RMS (paired Wilcoxon): " + ", ".join(
    "%d PAM p = %.1e" % (T, stats.wilcoxon(R[T]["rms_raw"], R[T]["rms_cor"]).pvalue) for T in times))
