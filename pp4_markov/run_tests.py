#!/usr/bin/env python3
"""Known-answer tests for PP4.  python3 run_tests.py"""
import os, random, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "common"))
from markov import MarkovModel
from redundancy import RedundancyFilter
from evaluate import chi_square_homogeneity, word_counts
from bioutil import AMINO

fails = 0
def check(name, cond, info=""):
    global fails
    print(("PASS  " if cond else "FAIL  ") + name + ("  " + info if info else ""))
    fails += 0 if cond else 1
rng = random.Random(4)

# order-0 probabilities are the smoothed letter frequencies
m = MarkovModel("ACGT", 0, pseudocount=0).fit(["AAAC"])
p = m.probs("")
check("order 0 probabilities = letter frequencies (A .75, C .25)", abs(p["A"] - .75) < 1e-12 and abs(p["C"] - .25) < 1e-12 and p["G"] == 0)

# order 1 on a strict alternation learns the alternation
m = MarkovModel("AB", 1, pseudocount=0.01).fit(["ABABABABABABABABABAB"])
g = m.generate(40, rng)
check("order 1 trained on ABAB... generates alternating letters", all(g[i] != g[i + 1] for i in range(len(g) - 1)), g[:20])

# back-off: an unseen context falls back to a shorter one
m = MarkovModel("ABC", 2, pseudocount=0.5).fit(["AAAB"])
check("unseen context CC backs off without error", abs(sum(m.probs("CC").values()) - 1) < 1e-12)

# a model reproduces its own training statistics: 3-mer counts of generated data
dna = "".join(rng.choice("AACGT") for _ in range(60000))      # A has probability 2/5, the others 1/5
m = MarkovModel("ACGT", 0).fit([dna])
gen = m.generate(60000, rng)
fa = gen.count("A") / len(gen)
check("order 0 model reproduces a 2:1:1:1 composition (A about 0.40)", abs(fa - 0.4) < 0.01, "A=%.3f" % fa)

# chi-square: identical counts are never rejected, very different counts always are
c1 = {"A": 500, "C": 500}
_, _, pval = chi_square_homogeneity(c1, dict(c1))
check("chi-square: identical tables give p = 1", pval > 0.99)
_, _, pval = chi_square_homogeneity(c1, {"A": 900, "C": 100})
check("chi-square: 50/50 vs 90/10 is rejected (p < 1e-10)", pval < 1e-10, "p=%.2g" % pval)
# calibration: two samples from the SAME iid model are rejected about 5 % of the time
m = MarkovModel("ACGT", 0).fit([dna])
rej = 0
for _ in range(300):
    a, b = m.generate(3000, rng), m.generate(3000, rng)
    rej += chi_square_homogeneity(word_counts([a], 2), word_counts([b], 2))[2] < 0.05
check("calibration: same-model samples rejected %.1f%% (expect 5%%, allowed 2-9%%)" % (rej / 3.0), 6 <= rej <= 27)

# redundancy filter
f = RedundancyFilter("protein")
base = "".join(rng.choice(AMINO) for _ in range(300))
f.add(base)
close = "".join(c if rng.random() > 0.2 else rng.choice(AMINO) for c in base)       # about 80 % identical
unrelated = "".join(rng.choice(AMINO) for _ in range(300))
check("redundancy filter rejects an 80%-identical copy", not f.try_add(close)[0])
check("redundancy filter accepts an unrelated protein", f.try_add(unrelated)[0])
print("\n%d failure(s)" % fails)
sys.exit(1 if fails else 0)
