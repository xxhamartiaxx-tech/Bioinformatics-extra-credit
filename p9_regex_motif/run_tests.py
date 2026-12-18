#!/usr/bin/env python3
"""Known-answer tests for P9. Run:  python3 run_tests.py"""
import random, re, sys
from collections import Counter
from regex_motif import (make_units, token_to_regex, scramble, prf, regex_len, learn,
                         split_by_fold, cross_validate, DEFAULT_CLASSES)

AMINO = "ACDEFGHIKLMNPQRSTVWY"
fails = 0


def check(name, ok, info=""):
    global fails
    print("%s  %s  %s" % ("PASS" if ok else "FAIL", name, info))
    fails += 0 if ok else 1


def toy_alignment(n, rng):
    """n random 14-residue sequences with a motif planted in columns 4..9."""
    seqs = []
    for _ in range(n):
        s = [rng.choice(AMINO) for _ in range(14)]
        s[4], s[5], s[6], s[7] = "C", rng.choice("DE"), rng.choice(AMINO), rng.choice(AMINO)
        s[8], s[9] = rng.choice("ILMV"), "P"
        seqs.append("".join(s))
    return seqs


units = make_units(DEFAULT_CLASSES)
check("make_units: 8 default units cover all 20 letters once",
      "".join(sorted("".join(units))) == AMINO and len(units) == 8)
check("make_units('none') gives 20 single letters", make_units("none") == list(AMINO))
check("make_units: unlisted letters become singletons", make_units("ST") == ["ST"] + [a for a in AMINO if a not in "ST"])

i_ilmv, i_st = units.index("ILMV"), units.index("ST")
check("token_to_regex: class -> [ILMV], two units -> merged sorted class",
      token_to_regex(frozenset([i_ilmv]), units) == "[ILMV]" and token_to_regex(frozenset([i_ilmv, i_st]), units) == "[ILMSTV]")
check("token_to_regex: single-letter unit has no brackets; all units -> '.'",
      token_to_regex(frozenset([units.index("C")]), units) == "C" and token_to_regex(frozenset(range(8)), units) == ".")
check("regex_len counts positions", regex_len("[AG]....[AG][HKR][ST]") == 8 and regex_len("G....GK[ST]") == 8)

rng = random.Random(5)
s = "ACDEFGHIKLMNPQRSTVWYAAC"
sc = scramble(s, rng)
check("scramble keeps composition, changes order", Counter(sc) == Counter(s) and sc != s)

p, r, f = prf("AB", ["XAB", "AB", "AX", "ZZ"], ["AB", "BA", "QQ", "WW"])
check("prf known answer: tp=2 fp=1 fn=2 -> P=2/3 R=1/2 F1=4/7",
      abs(p - 2 / 3) < 1e-9 and abs(r - 0.5) < 1e-9 and abs(f - 4 / 7) < 1e-9, "%.3f %.3f %.3f" % (p, r, f))

tr, te = split_by_fold(list("abcdefghij"), 0.8, rng)
check("split_by_fold: 8 train + 2 test, disjoint", len(tr) == 8 and len(te) == 2 and not set(tr) & set(te))

# learner on a toy alignment with a planted motif
seqs = toy_alignment(150, random.Random(1))
rx, ind = learn(seqs[:120], units, random.Random(2))
sc_test = prf(rx, seqs[120:], [scramble(x, random.Random(i)) for i, x in enumerate(seqs[120:])])
check("learner recovers planted motif C[DE]..[ILMV]P (toy, classes)", sc_test[2] > 0.95,
      "regex %s  P/R/F1 %.2f %.2f %.2f" % ((rx,) + sc_test))
# every token must be a union of whole equivalence classes
ok = True
for tok in re.findall(r"\[[A-Z]+\]|[A-Z]", rx):
    letters = set(tok.strip("[]"))
    for u in units:
        if letters & set(u) and not set(u) <= letters:
            ok = False
check("regex tokens are unions of whole equivalence classes", ok, rx)
check("regex has no wildcard at either end", not rx.startswith(".") and not rx.endswith("."), rx)
check("regex is short: no longer than the 6-column planted window", regex_len(rx) <= 6, "length %d" % regex_len(rx))

# the same alignment with 'none' (single letters) finds the exact motif letters
rx1, _ = learn(seqs[:120], make_units("none"), random.Random(2))
check("no-class learner finds a motif regex with F1>0.95",
      prf(rx1, seqs[120:], [scramble(x, random.Random(i)) for i, x in enumerate(seqs[120:])])[2] > 0.95, rx1)

# pure noise: nothing to learn -> no regex can reach good F1 on held-out data
noise = ["".join(random.Random(i).choice(AMINO) for _ in range(14)) for i in range(150)]
rxn, _ = learn(noise[:120], units, random.Random(3))
pn = prf(rxn, noise[120:], [scramble(x, random.Random(i)) for i, x in enumerate(noise[120:])])
check("random sequences: held-out F1 stays near chance (<0.75), no fake motif", pn[2] < 0.75, "regex %s F1 %.2f" % (rxn, pn[2]))

rows = cross_validate(seqs, units, 5, random.Random(4))
check("5-fold CV returns 5 rows with mean F1 > 0.95", len(rows) == 5 and sum(r[3] for r in rows) / 5 > 0.95,
      "mean F1 %.3f" % (sum(r[3] for r in rows) / 5))

# --- gaps and other symbols in the alignment, and bad class definitions ---
gap_units = make_units(DEFAULT_CLASSES, "-*")
check("make_units with extra symbols adds one single-letter unit per symbol", gap_units[-2:] == ["-", "*"] and len(gap_units) == 10, str(gap_units))
gi = lambda ch: [k for k, u in enumerate(gap_units) if ch in u][0]
tok = token_to_regex(frozenset([gi("-"), gi("*")]), gap_units)
check("a class of '-' and '*' is escaped, so it is not read as a range", re.compile(tok).findall("a-*b") == ["-", "*"], tok)
check("regex_len counts escaped symbols and classes", regex_len(r"[\*\-A]C\-.[ST]") == 5)
for bad, why in (("ILMV,IVA", "a letter in two classes"), ("ILMV,B9", "a non-amino-acid letter")):
    try:
        make_units(bad)
        check("make_units rejects " + why, False)
    except ValueError:
        check("make_units rejects " + why, True)
tr, te = split_by_fold(list("abcdefghij"), 0.99, random.Random(1))
check("split_by_fold always leaves at least one test sequence", len(te) >= 1 and len(tr) >= 1, "%d/%d" % (len(tr), len(te)))

gapped = []
rg = random.Random(11)
for x in toy_alignment(150, random.Random(1)):
    x = list(x)
    if rg.random() < 0.3:
        x[1] = "-"                       # gaps in a column outside the motif
    gapped.append("".join(x))
gunits = make_units(DEFAULT_CLASSES, "-")
rxg, _ = learn(gapped[:120], gunits, random.Random(2))
pg = prf(rxg, gapped[120:], [scramble(x, random.Random(i)) for i, x in enumerate(gapped[120:])])
check("alignment with gap symbols: learner still finds the motif (F1 > 0.95)", pg[2] > 0.95, "regex %s F1 %.2f" % (rxg, pg[2]))

print("\n%d failure(s)" % fails)
sys.exit(1 if fails else 0)
