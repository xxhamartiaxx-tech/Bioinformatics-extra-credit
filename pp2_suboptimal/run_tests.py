#!/usr/bin/env python3
"""Known-answer tests for PP2.  python3 run_tests.py  (exit 0 = all pass)"""
import os, random, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "common"))
from bioutil import read_fasta, read_matrix, find_matrix, AMINO
from suboptimal import suboptimal_alignments, rescore

B62 = read_matrix(find_matrix("BLOSUM62"))
NUC = read_matrix(find_matrix("NUC.4.4"))
td = os.path.join(here, "test_data")
rd = lambda f: read_fasta(os.path.join(td, f))[0][1]
fails = 0
def check(name, cond, info=""):
    global fails
    print(("PASS  " if cond else "FAIL  ") + name + ("  " + info if info else ""))
    fails += 0 if cond else 1

def reference_best(a, b, mat, go, ge, used, used_score):
    """Independent affine Smith-Waterman (H/E/F formulation) -> best score only."""
    n, m = len(a), len(b)
    H = [[0] * (m + 1) for _ in range(n + 1)]
    E = [[-1e9] * (m + 1) for _ in range(n + 1)]
    F = [[-1e9] * (m + 1) for _ in range(n + 1)]
    best = 0
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            E[i][j] = max(H[i - 1][j] - go - ge, E[i - 1][j] - ge)
            F[i][j] = max(H[i][j - 1] - go - ge, F[i][j - 1] - ge)
            s = used_score if (i, j) in used else mat[(a[i - 1], b[j - 1])]
            H[i][j] = max(0, H[i - 1][j - 1] + s, E[i][j], F[i][j])
            best = max(best, H[i][j])
    return best

def overlap(x0, x1, y0, y1):
    return max(0, min(x1, y1) - max(x0, y0) + 1)

# 1. protein repeat found by two alignments
P, Q = rd("repeat_protein.fa"), rd("domain_query.fa")
al = suboptimal_alignments(P, Q, B62, n=3)
check("protein: top 2 alignments cover domain copies 41-100 and 151-210",
      overlap(al[0]["a_start"], al[0]["a_end"], 41, 100) >= 55 and overlap(al[1]["a_start"], al[1]["a_end"], 151, 210) >= 55,
      "%d-%d, %d-%d" % (al[0]["a_start"], al[0]["a_end"], al[1]["a_start"], al[1]["a_end"]))
check("scores non-increasing", all(al[k]["score"] >= al[k + 1]["score"] for k in range(len(al) - 1)),
      str([a["score"] for a in al]))
sets = [set(a["pairs"]) for a in al]
check("no letter pair shared between alignments", all(not (sets[i] & sets[j]) for i in range(len(sets)) for j in range(i)))
check("reported score == score recomputed from the rows", all(abs(rescore(a, B62, 11, 1) - a["score"]) < 1e-9 for a in al))

# 2. DNA repeat
D, DQ = rd("dna_repeat.fa"), rd("dna_query.fa")
al = suboptimal_alignments(D, DQ, NUC, n=3, gap_open=5, gap_extend=2)
check("DNA: top 2 alignments cover unit copies 61-140 and 211-290",
      sorted([(a["a_start"], a["a_end"]) for a in al[:2]])[0][0] in range(55, 70) and sorted([(a["a_start"], a["a_end"]) for a in al[:2]])[1][0] in range(205, 220),
      str([(a["a_start"], a["a_end"], a["score"]) for a in al]))

# 3. self alignment: first = whole diagonal, second finds the repeat offset by 110
al = suboptimal_alignments(P, P, B62, n=3)
check("self-alignment: #1 is the full trivial diagonal (250 identities)", al[0]["row_a"] == al[0]["row_b"] == P)
off = [a["b_start"] - a["a_start"] for a in al[1:3]]
check("self-alignment: #2 and #3 are the repeat (offset +-110, mirror images)", sorted(off) == [-110, 110], str(off))

# 4. random pairs: every alignment's score equals independent reference computed with the same used-set
random.seed(4)
ok = True
for t in range(25):
    a = "".join(random.choice(AMINO) for _ in range(random.randint(30, 60)))
    b = a[5:25] + "".join(random.choice(AMINO) for _ in range(15)) + a[30:45]   # shares two pieces with a
    res = suboptimal_alignments(a, b, B62, n=4)
    used = set()
    for r in res:
        if abs(reference_best(a, b, B62, 11, 1, used, 0) - r["score"]) > 1e-9:
            ok = False
        used.update(r["pairs"])
check("25 random cases x 4 alignments: score == independent affine Smith-Waterman on the masked matrix", ok)

# 5. overlap statistics: zero-score vs forbidden used pairs (documented in the report)
random.seed(8)
over0 = overN = tot = 0
for t in range(60):
    a = "".join(random.choice(AMINO) for _ in range(80))
    b = "".join(random.choice(AMINO) for _ in range(80))
    for us, name in ((0, "zero"), (-10 ** 6, "forbid")):
        res = suboptimal_alignments(a, b, B62, n=5, used_score=us, min_score=1)
        seen = set()
        shared = 0
        for r in res:
            shared += len(seen & set(r["pairs"])); seen |= set(r["pairs"])
        if name == "zero": over0 += shared
        else: overN += shared
    tot += 1
print("INFO  shared pairs over %d random pairs of 80-mers (5 alignments each): used_score=0 -> %d, forbidden -> %d" % (tot, over0, overN))
check("with used pairs forbidden, alignments never share a pair", overN == 0)
print("\n%d failure(s)" % fails)
sys.exit(1 if fails else 0)
