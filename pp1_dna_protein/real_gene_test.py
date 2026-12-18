#!/usr/bin/env python3
"""Real-data test for PP1: align Augustus-predicted proteins back to their own
genomic DNA (flanks + introns included) and compare the recovered exon
boundaries with the annotation.  Usage: real_gene_test.py [n_genes] [seed]"""
import os, random, sys, time
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "common"))
from bioutil import read_matrix, find_matrix
import genes as G
from dna_protein_align import align, format_alignment

n_genes = int(sys.argv[1]) if len(sys.argv) > 1 else 12
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 3
frame_open = float(sys.argv[3]) if len(sys.argv) > 3 else 12.0
quiet = len(sys.argv) > 4 and sys.argv[4] == "quiet"
random.seed(seed)
M = read_matrix(find_matrix("BLOSUM62"))
allg = G.load_genes()
cands = []
for gid, g in allg.items():
    if 2 <= len(g["cds"]) <= 4:
        rec = G.gene_record(g, flank=60)
        if 120 <= len(rec["protein"]) <= 350 and "*" not in rec["protein"] and "N" not in rec["dna"]:
            cands.append(rec)
random.shuffle(cands)
sel = cands[:n_genes]
rows, tot_ex, hit_ex = [], 0, 0
shown = False
for rec in sel:
    t0 = time.time()
    aln = align(rec["dna"], rec["protein"], M, 11, 1, frame_open, 0, "local")
    segs = aln.exons()
    true = rec["exons"]
    # an exon is 'recovered' if some aligned segment has both boundaries within 6 nt
    ok = 0
    for (a, b) in true:
        if any(abs(sa - a) <= 6 and abs(sb - b) <= 6 for sa, sb, _ in segs):
            ok += 1
    tot_ex += len(true); hit_ex += ok
    st = aln.stats()
    rows.append((rec["id"], rec["strand"], len(rec["dna"]), len(rec["protein"]), len(true),
                 len(segs), ok, 100.0 * st["identities"] / len(rec["protein"]), time.time() - t0))
    if not shown and len(true) == 3:
        shown = True
        example = (rec, aln)
if not quiet: print("%-10s %s %6s %5s %6s %6s %6s %7s %6s" % ("gene", "str", "nt", "aa", "exons", "segs", "found", "ident%", "sec"))
for r in (rows if not quiet else []):
    print("%-10s %s %6d %5d %6d %6d %6d %7.1f %6.1f" % r)
n_extra = sum(1 for r in rows if r[5] > r[4])
print("\nframe_open=%g: genes with extra (spurious) segments: %d / %d" % (frame_open, n_extra, len(rows)))
print("exons recovered within +-6 nt on both ends: %d / %d (%.1f%%)" % (hit_ex, tot_ex, 100.0 * hit_ex / tot_ex))
if shown and not quiet:
    rec, aln = example
    print("\nExample (%s, true exons %s):" % (rec["id"], rec["exons"]))
    print("aligned segments:", aln.exons())
    print(format_alignment(aln, "DNA", "Protein", 20)[:3200])
