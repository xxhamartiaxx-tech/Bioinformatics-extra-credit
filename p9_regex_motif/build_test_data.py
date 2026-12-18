#!/usr/bin/env python3
"""Build the P9 test alignment from REAL proteins (Augustus predictions in ../data).

There is no aligner in this project, so we derive an *ungapped* alignment the
simple way: find every predicted protein that contains the P-loop / Walker-A
ATP-binding motif  G....GK[ST]  and cut a fixed 16-residue window around it
(3 residues before the motif, 5 after).  Every window has the same length, so
the windows are already aligned column for column.  Identical windows are
dropped.  The planted motif is the "ground truth" the learner should rediscover.
"""
import os, re, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "common"))
from bioutil import write_fasta
import genes as G

MOTIF = re.compile(r"G.{4}GK[ST]")
BEFORE, AFTER = 3, 5          # window = 3 + 8 (motif) + 5 = 16 columns

windows, seen = [], set()
for gid, g in G.load_genes().items():
    prot = G.gene_record(g)["protein"]
    for m in MOTIF.finditer(prot):
        a, b = m.start() - BEFORE, m.end() + AFTER
        if a < 0 or b > len(prot):
            continue
        w = prot[a:b]
        if "X" in w or "*" in w or w in seen:
            continue
        seen.add(w)
        windows.append(("%s_%d" % (gid, m.start() + 1), w))
        break                       # one window per protein
print("proteins with motif windows:", len(windows))
write_fasta(windows, os.path.join(here, "test_data", "walkerA_windows.fa"))
