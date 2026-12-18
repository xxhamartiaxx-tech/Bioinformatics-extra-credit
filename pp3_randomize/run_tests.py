#!/usr/bin/env python3
"""Tests for PP3.  python3 run_tests.py  (exit code 0 = all pass)"""
import itertools, os, random, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "common"))
from bioutil import read_fasta, kmer_counts
from randomize import euler_randomize, sample_sequence

fails = 0
def check(name, cond, info=""):
    global fails
    print(("PASS  " if cond else "FAIL  ") + name + ("  " + info if info else ""))
    fails += 0 if cond else 1

dna = read_fasta(os.path.join(here, "test_data", "real_dna.fa"))[0][1]
prot = read_fasta(os.path.join(here, "test_data", "real_protein.fa"))[0][1]
toy = read_fasta(os.path.join(here, "test_data", "alnum_toy.fa"))[0][1]
rng = random.Random(5)

# 1. Euler solution is exact for every k, every alphabet, and keeps the two ends
for name, seq, ks in (("DNA", dna, range(1, 8)), ("protein", prot, range(1, 5)), ("alphanumeric", toy, range(1, 4))):
    ok_counts = ok_ends = ok_changed = True
    for k in ks:
        for _ in range(20):
            r = euler_randomize(seq, k, rng)
            ok_counts &= kmer_counts(r, k) == kmer_counts(seq, k)
            ok_ends &= r[:k - 1] == seq[:k - 1] and r[len(r) - k + 1:] == seq[len(seq) - k + 1:]
            ok_changed &= len(r) == len(seq)
    check("euler exact k-mer counts, %s, k=%d..%d (20 runs each)" % (name, ks[0], ks[-1]), ok_counts and ok_changed)
    check("euler keeps first and last (k-1) letters, %s" % name, ok_ends)

# 2. Euler output is really random (not just the original back again)
same = sum(euler_randomize(dna, 3, rng) == dna for _ in range(50))
check("euler k=3 on a 1 kb sequence returns the original only %d/50 times" % same, same == 0)
check("different seeds give different outputs", euler_randomize(dna, 2, random.Random(1)) != euler_randomize(dna, 2, random.Random(2)))

# 3. Uniformity on a small case: enumerate ALL sequences with the same 2-mer counts and ends
seq = "ABAABBABAB"
k = 2
target = kmer_counts(seq, k)
valid = set()
for tail in itertools.product("AB", repeat=len(seq) - 2):
    cand = seq[0] + "".join(tail) + seq[-1]
    if kmer_counts(cand, k) == target:
        valid.add(cand)
draws = 20000
freq = {v: 0 for v in valid}
for _ in range(draws):
    freq[euler_randomize(seq, k, rng)] += 1
expected = draws / len(valid)
chi2 = sum((f - expected) ** 2 / expected for f in freq.values())
df = len(valid) - 1
# 99.9% critical value approximated by the Wilson-Hilferty formula (no scipy needed)
z = 3.09
crit = df * (1 - 2 / (9 * df) + z * (2 / (9 * df)) ** 0.5) ** 3
check("euler is uniform over all %d valid sequences of a toy case (chi2=%.1f, 99.9%% limit %.1f, df=%d)" %
      (len(valid), chi2, crit, df), set(freq) == valid and chi2 < crit)

# 4. Sampling methods: right length/alphabet, not exact in general, k=1 without replacement is exact
for rep in (True, False):
    r = sample_sequence(dna, 3, rng, rep)
    check("sampling (replacement=%s) keeps length and alphabet" % rep, len(r) == len(dna) and set(r) <= set(dna))
r = sample_sequence(dna, 1, rng, False)
check("sampling without replacement at k=1 is a pure shuffle (exact composition)", kmer_counts(r, 1) == kmer_counts(dna, 1))
r = sample_sequence(dna, 4, rng, True)
check("sampling with replacement at k=4 is NOT exact (as expected)", kmer_counts(r, 4) != kmer_counts(dna, 4))
print("\n%d failure(s)" % fails)
sys.exit(1 if fails else 0)
