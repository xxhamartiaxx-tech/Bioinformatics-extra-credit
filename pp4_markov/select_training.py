#!/usr/bin/env python3
"""Choose mutually non-redundant sequences from the supplied assembly.

  DNA     : random 2000-nt windows of the SPAdes contigs (no N, no overlap),
            kept only if < 50 % identical to every window already kept.
  protein : proteins translated from Augustus gene models (100-1500 aa),
            kept only if < 30 % identical to every protein already kept.

All kept sequences are mutually non-redundant, then split at random into
  train   : used to build the Markov models
  testA   : held-out 'real' data compared with generated data
  testB   : a second held-out real set, used only as a real-vs-real control
Writes test_data/<kind>_{train,testA,testB}.fa and results/<kind>_selection.tsv.

  python3 select_training.py --kind dna     --n-train 300 --n-test 100
  python3 select_training.py --kind protein --n-train 500 --n-test 150
"""
import argparse
import os
import random
import sys
from collections import Counter

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "common"))
from bioutil import write_fasta, translate  # noqa: E402
import genes as G                            # noqa: E402
from redundancy import RedundancyFilter      # noqa: E402

WINDOW = 2000


def dna_candidates(rng):
    """Endless stream of (name, sequence) random non-overlapping windows."""
    genome = G.genome()
    names = list(genome)
    weights = [len(genome[n]) for n in names]
    used = {n: [] for n in names}
    while True:
        n = rng.choices(names, weights)[0]
        if len(genome[n]) < WINDOW:
            continue
        start = rng.randrange(0, len(genome[n]) - WINDOW)
        if any(abs(start - s) < WINDOW for s in used[n]):
            continue
        seq = genome[n][start:start + WINDOW]
        if set(seq) - set("ACGT"):
            continue
        used[n].append(start)
        yield "%s:%d-%d" % (n, start + 1, start + WINDOW), seq


def protein_candidates(rng):
    """Yield (name, protein) for Augustus gene models of 100-1500 aa with only the 20 standard
    letters, in random order."""
    genes = list(G.load_genes().values())
    rng.shuffle(genes)
    for g in genes:
        rec = G.gene_record(g)
        p = rec["protein"]
        if 100 <= len(p) <= 1500 and set(p) <= set("ACDEFGHIKLMNPQRSTVWY"):
            yield "%s %s:%d-%d(%s)" % (g["id"], *rec["genomic"], g["strand"]), p


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--kind", choices=["dna", "protein"], required=True)
    ap.add_argument("--n-train", type=int, required=True)
    ap.add_argument("--n-test", type=int, required=True, help="size of testA and of testB")
    ap.add_argument("--seed", type=int, default=2024)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    need = a.n_train + 2 * a.n_test
    filt = RedundancyFilter(a.kind)
    kept, rejected, tried = [], [], 0
    gen = dna_candidates(rng) if a.kind == "dna" else protein_candidates(rng)
    for name, seq in gen:
        tried += 1
        ok, sim, sid = filt.try_add(seq)
        if ok:
            kept.append((name, seq, sim))
        else:
            rejected.append((name, sim))
        if len(kept) == need:
            break
    rng.shuffle(kept)
    parts = {"train": kept[:a.n_train], "testA": kept[a.n_train:a.n_train + a.n_test],
             "testB": kept[a.n_train + a.n_test:]}
    for label, recs in parts.items():
        write_fasta([(n, s) for n, s, _ in recs], os.path.join(here, "test_data", "%s_%s.fa" % (a.kind, label)))
    with open(os.path.join(here, "results", "%s_selection.tsv" % a.kind), "w") as fh:
        fh.write("set\tname\tlength\tmax_identity_to_earlier_kept\n")
        for label, recs in parts.items():
            for n, s, sim in recs:
                fh.write("%s\t%s\t%d\t%.3f\n" % (label, n, len(s), sim))
    sims = sorted(sim for _, _, sim in kept)
    rej = sorted(sim for _, sim in rejected)
    print("kind=%s threshold=%.2f  candidates examined=%d  kept=%d  rejected as redundant=%d" %
          (a.kind, filt.threshold, tried, len(kept), len(rejected)))
    print("kept: max identity to any earlier kept sequence: median %.3f  95th pct %.3f  max %.3f" %
          (sims[len(sims) // 2], sims[int(len(sims) * .95)], sims[-1]))
    if rej:
        print("rejected: identity median %.3f, max %.3f" % (rej[len(rej) // 2], rej[-1]))
    for label, recs in parts.items():
        print("%-6s %4d sequences, %8d letters" % (label, len(recs), sum(len(s) for _, s, _ in recs)))


if __name__ == "__main__":
    main()
