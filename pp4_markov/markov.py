#!/usr/bin/env python3
"""PP4 - Markov models of order 0..N for DNA / protein, and sequence generation.

An order-N model gives P(next letter | previous N letters).  We keep the counts
for *every* order 0..N because
  * the first N letters of a generated sequence only have a shorter context
    (position i uses the order-i model on the whole prefix), and
  * if a context was never seen in the training data we "back off" to the
    next shorter context instead of failing.

Probabilities use additive smoothing:  p = (count + a) / (total + a * |alphabet|).

Command line:
  python3 markov.py build    --train t.fa --order 2 --alphabet protein --out model.json
  python3 markov.py generate --model model.json --length 300 --n 5 --seed 1 > gen.fa
"""
import argparse
import bisect
import json
import math
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from bioutil import read_fasta_nonempty, write_fasta, BASES, AMINO  # noqa: E402

ALPHABETS = {"dna": BASES, "protein": AMINO}


class MarkovModel:
    """Markov model of a given order over an alphabet, with back-off to shorter contexts.
    fit() counts, probs() gives probabilities, generate() samples, bits_per_letter() scores held-out data."""
    def __init__(self, alphabet, order, pseudocount=0.5):
        self.alphabet = alphabet
        self.order = order
        self.a = pseudocount
        # counts[o][context] = {letter: count}   for o = 0..order
        self.counts = [dict() for _ in range(order + 1)]
        self._cum = {}                       # cache: context -> cumulative probabilities

    # ------------------------------------------------------------ training
    def fit(self, seqs):
        """Count every (context, next letter) pair in the training sequences."""
        for seq in seqs:
            for i, letter in enumerate(seq):
                if letter not in self.alphabet:
                    continue                  # skip N, X ...
                for o in range(0, min(self.order, i) + 1):
                    ctx = seq[i - o:i]
                    if any(c not in self.alphabet for c in ctx):
                        continue
                    row = self.counts[o].setdefault(ctx, {})
                    row[letter] = row.get(letter, 0) + 1
        if not self.counts[0]:
            raise ValueError("none of the training letters belongs to the %d-letter alphabet" % len(self.alphabet))
        self._cum = {}
        return self

    # --------------------------------------------------------- probabilities
    def _find_context(self, context):
        """Longest suffix (<= order) of `context` that was seen in training."""
        context = context[-self.order:] if self.order else ""
        while context not in self.counts[len(context)]:
            context = context[1:]            # back off: drop the oldest letter
        return context

    def probs(self, context):
        """Return {letter: probability} for the next letter."""
        ctx = self._find_context(context)
        row = self.counts[len(ctx)][ctx]
        total = sum(row.values())
        denom = total + self.a * len(self.alphabet)
        return {x: (row.get(x, 0) + self.a) / denom for x in self.alphabet}

    def _cumulative(self, ctx):
        """Cumulative probabilities of the next letter for a context (cached); used for sampling."""
        if ctx not in self._cum:
            p = self.probs(ctx)
            run, cum = 0.0, []
            for x in self.alphabet:
                run += p[x]
                cum.append(run)
            self._cum[ctx] = cum
        return self._cum[ctx]

    # ------------------------------------------------------------ generation
    def generate(self, length, rng):
        """Draw one sequence by sampling letter after letter."""
        out = []
        for _ in range(length):
            ctx = "".join(out[-self.order:]) if self.order else ""
            cum = self._cumulative(ctx)
            u = rng.random() * cum[-1]
            out.append(self.alphabet[bisect.bisect_left(cum, u)])
        return "".join(out)

    # ------------------------------------------------------------ evaluation
    def bits_per_letter(self, seqs):
        """Average -log2 P(letter | context) on (held-out) sequences."""
        total, n = 0.0, 0
        for seq in seqs:
            for i, x in enumerate(seq):
                if x not in self.alphabet:
                    continue
                total -= math.log2(self.probs(seq[max(0, i - self.order):i])[x])
                n += 1
        return total / n

    # ------------------------------------------------------------ save / load
    def save(self, path):
        with open(path, "w") as fh:
            json.dump(dict(alphabet=self.alphabet, order=self.order, a=self.a, counts=self.counts), fh)

    @classmethod
    def load(cls, path):
        d = json.load(open(path))
        m = cls(d["alphabet"], d["order"], d["a"])
        m.counts = d["counts"]
        return m


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--train", required=True)
    b.add_argument("--order", type=int, required=True)
    b.add_argument("--alphabet", choices=ALPHABETS, required=True)
    b.add_argument("--pseudocount", type=float, default=0.5)
    b.add_argument("--out", required=True)
    g = sub.add_parser("generate")
    g.add_argument("--model", required=True)
    g.add_argument("--length", type=int, default=300)
    g.add_argument("--n", type=int, default=1)
    g.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    if a.cmd == "build":
        seqs = [s for _, s in read_fasta_nonempty(a.train)]
        alphabet = ALPHABETS[a.alphabet]
        n_letters = sum(map(len, seqs))
        n_outside = sum(c not in alphabet for s in seqs for c in s)
        if n_outside > 0.05 * n_letters:
            sys.stderr.write("warning: %.0f%% of the training letters are not in the %s alphabet and are ignored "
                             "(wrong --alphabet?)\n" % (100.0 * n_outside / n_letters, a.alphabet))
        try:
            model = MarkovModel(alphabet, a.order, a.pseudocount).fit(seqs)
        except ValueError as e:
            sys.exit("error: %s" % e)
        model.save(a.out)
        print("order-%d %s model from %d sequences (%d letters) -> %s" %
              (a.order, a.alphabet, len(seqs), sum(map(len, seqs)), a.out))
    else:
        m = MarkovModel.load(a.model)
        rng = random.Random(a.seed)
        write_fasta([("generated_%d order%d" % (i + 1, m.order), m.generate(a.length, rng))
                     for i in range(a.n)])


if __name__ == "__main__":
    main()
