#!/usr/bin/env python3
"""PP5 summary experiments (30 simulated families of 20 leaves each).
 1. effect of evolutionary time on true vs observed distances
 2. effect of the waiting-time distribution (constant probability / gamma / normal)"""
import statistics as st
from evolve import simulate

def summarize(**kw):
    """Simulate 30 families (seeds 1000-1029) with the given settings.  Returns lists of total tree
    length, mean true and mean observed pair distance, and number of skeleton attempts."""
    tl, tp, op, att = [], [], [], []
    for s in range(30):
        sim = simulate(seed=1000 + s, **kw)
        n = len(sim.names)
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        tl.append(sim.tree.total_length())
        tp.append(st.mean(sim.true[i][j] for i, j in pairs))
        op.append(st.mean(sim.observed[i][j] for i, j in pairs))
        att.append(sim.attempts)
    return tl, tp, op, att

print("1. 20 leaves, 300 residues, extinction/speciation = 0.3, constant-probability events")
print("%6s %22s %16s %16s %10s %16s" % ("PAM", "tree length (mut.)", "true pair dist", "observed diffs", "obs/true", "skeleton tries"))
for T in (50, 100, 200):
    tl, tp, op, att = summarize(n_leaves=20, time=T, length=300)
    print("%6d %12.0f +- %5.0f %9.1f +- %4.1f %9.1f +- %4.1f %10.2f %10.0f +- %4.0f" %
          (T, st.mean(tl), st.stdev(tl), st.mean(tp), st.stdev(tp), st.mean(op), st.stdev(op), st.mean(op) / st.mean(tp), st.mean(att), st.stdev(att)))

print("\n2. 20 leaves, 100 PAM: waiting-time distribution of speciation / extinction events")
print("%-22s %22s %16s %16s" % ("distribution", "tree length (mut.)", "true pair dist", "skeleton tries"))
for dist, shape in (("geometric", 0), ("gamma", 1.0), ("gamma", 3.0), ("gamma", 10.0), ("normal", 3.0)):
    tl, tp, op, att = summarize(n_leaves=20, time=100, length=300, dist=dist, shape=shape or 3.0)
    label = dist + ("" if not shape else " (shape %g)" % shape if dist == "gamma" else " (cv 1/%g)" % shape)
    print("%-22s %12.0f +- %5.0f %9.1f +- %4.1f %10.0f +- %4.0f" % (label, st.mean(tl), st.stdev(tl), st.mean(tp), st.stdev(tp), st.mean(att), st.stdev(att)))
