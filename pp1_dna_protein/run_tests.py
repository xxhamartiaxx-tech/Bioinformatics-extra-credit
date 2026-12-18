#!/usr/bin/env python3
"""Self-checking tests for PP1.  Run:  python3 run_tests.py   (exit code 0 = pass)"""
import os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "common"))
from bioutil import read_fasta, read_matrix, find_matrix
from dna_protein_align import align

M = read_matrix(find_matrix("BLOSUM62"))
td = os.path.join(here, "test_data")
rd = lambda n: read_fasta(os.path.join(td, n))[0][1]
prot, mut = rd("protein.fa"), rd("protein_mutant.fa")
fails = 0
def check(name, cond, info=""):
    global fails
    print(("PASS  " if cond else "FAIL  ") + name + ("  " + info if info else ""))
    fails += 0 if cond else 1

a = align(rd("dna_simple.fa"), prot, M, mode="local")
check("simple local: 120/120 identities, DNA 91-450", a.stats()["identities"] == 120 and (a.dna_start, a.dna_end) == (91, 450), str(a.score))
a = align(rd("dna_cds_only.fa"), prot, M, mode="global")
check("cds-only global == local score", abs(a.score - align(rd("dna_cds_only.fa"), prot, M, mode="local").score) < 1e-9, str(a.score))
a = align(rd("dna_frameshift.fa"), prot, M, mode="local")
check("1-nt insertion: one frame jump, 120 identities, segments 91-270 & 272-451",
      a.stats()["frame_jumps"] == 1 and a.stats()["identities"] == 120 and [(x, y) for x, y, _ in a.exons()] == [(91, 270), (272, 451)])
a = align(rd("dna_frameshift_midcodon.fa"), prot, M, mode="local")
check("insertion inside a codon: 119 identities (that residue is lost)", a.stats()["identities"] == 119)
a = align(rd("dna_intron44.fa"), prot, M, mode="local")
check("44-nt intron: one jump of 44 nt, 120 identities, score = 710-12",
      a.stats()["frame_jumps"] == 1 and a.stats()["identities"] == 120 and abs(a.score - 698) < 1e-9
      and [c["skipped"] for c in a.columns if c["t"] == "J"] == [44])
a = align(rd("dna_cds_intron44.fa"), prot, M, mode="global")
check("global with intron, no flanks: all 120 residues aligned, 1 jump", a.stats()["identities"] == 120 and a.stats()["frame_jumps"] == 1)
a2 = align(rd("dna_intron44.fa"), prot, M, frame_extend=0.25, mode="local")
check("affine frame penalty: score = 710 - 12 - 0.25*44", abs(a2.score - (710 - 12 - 0.25 * 44)) < 1e-9, str(a2.score))
a = align(rd("dna_simple.fa"), mut, M, mode="local")
st = a.stats()
check("mutant protein: 3 codon gaps + 3 residue gaps, 117 aligned columns", st["codon_gaps"] == 3 and st["residue_gaps"] == 3 and st["matches"] == 117, str(st))
# brute-force cross-check of the DP on tiny inputs (no frame jumps, local):
import itertools, random
from bioutil import CODON_TABLE
random.seed(1)
def sw_ref(d, p, go, ge):
    # reference affine SW over codon grid for a single frame (frame jumps disabled by huge penalty)
    best = 0
    for f in range(3):
        cod = [CODON_TABLE[d[i:i+3]] for i in range(f, len(d) - 2, 3)]
        n, m = len(cod), len(p)
        H = [[0]*(m+1) for _ in range(n+1)]; E = [[-1e9]*(m+1) for _ in range(n+1)]; F = [[-1e9]*(m+1) for _ in range(n+1)]
        for i in range(1, n+1):
            for j in range(1, m+1):
                E[i][j] = max(H[i-1][j] - go - ge, E[i-1][j] - ge)
                F[i][j] = max(H[i][j-1] - go - ge, F[i][j-1] - ge)
                H[i][j] = max(0, H[i-1][j-1] + M[(cod[i-1], p[j-1])], E[i][j], F[i][j])
                best = max(best, H[i][j])
    return best
ok = True
for _ in range(60):
    d = "".join(random.choice("ACGT") for _ in range(random.randint(30, 70)))
    p = "".join(random.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(random.randint(8, 20)))
    r = align(d, p, M, 11, 1, frame_open=10**6, mode="local")
    ref = sw_ref(d, p, 11, 1)
    got = r.score if r else 0
    if abs(got - ref) > 1e-9:
        ok = False; print("mismatch", d, p, got, ref); break
check("60 random cases: single-frame DP equals independent Smith-Waterman reference", ok)
print("\n%d failure(s)" % fails)
sys.exit(1 if fails else 0)
