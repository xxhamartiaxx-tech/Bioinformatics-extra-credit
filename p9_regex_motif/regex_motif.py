#!/usr/bin/env python3
"""P9 - learn a short regular expression that tells an alignment's sequences
apart from scrambled copies of themselves.

HOW IT WORKS (read top to bottom)
1. Data: the alignment's sequences are the POSITIVES.  For every positive we
   make a NEGATIVE by shuffling its letters (same composition, order destroyed).
2. A regex is a list of TOKENS, one per consecutive alignment column.
   A token is a set of "units"; a unit is one equivalence class (e.g. ILMV) or a
   single letter.  Token {ILMV} becomes the regex piece [ILMV]; a token holding
   all 20 letters becomes '.'.  Regex length = number of tokens.
3. A genetic algorithm (GA) searches for the regex with the best training F1,
   with a tiny penalty per token so that, among equally good regexes, the
   shortest wins.
4. The regex is scored on held-out sequences (precision, recall, F1) with
   either one train/test split (--fold 0.8) or k-fold cross validation (--cv 5).
"""
import argparse
import os
import random
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from bioutil import read_fasta_nonempty, AMINO  # noqa: E402

DEFAULT_CLASSES = "ILMV,DENQ,HKR,ST,AG,FWY,C,P"
LENGTH_PENALTY = 0.002      # F1 points charged per token: only breaks ties


# ----------------------------------------------------------------- units ---
def make_units(classes, extra=""):
    """Turn 'ILMV,DENQ,...' into a list of letter-strings (the units).
    Letters not mentioned become their own single-letter unit.
    classes='none' gives 20 single-letter units (no equivalence).
    extra = other symbols found in the data (gap '-', X, ...): each becomes one more single-letter unit.
    Raises ValueError if a class contains a non-amino-acid letter or a letter is in two classes."""
    units = [] if classes.lower() == "none" else [c.strip().upper() for c in classes.split(",") if c.strip()]
    used = set()
    for u in units:
        for ch in u:
            if ch not in AMINO:
                raise ValueError("class %s contains %r, which is not one of the 20 amino-acid letters" % (u, ch))
            if ch in used:
                raise ValueError("the letter %s is in more than one class" % ch)
            used.add(ch)
    units += [a for a in AMINO + "".join(c for c in extra if c not in AMINO) if a not in used]
    return units


# ---------------------------------------------------------------- tokens ---
def token_to_regex(token, units):
    """token = frozenset of unit indices -> regex piece."""
    letters = sorted("".join(units[u] for u in token))
    if len(letters) == sum(len(u) for u in units):       # every letter allowed
        return "."
    if len(letters) == 1:
        return re.escape(letters[0])
    return "[" + "".join(re.escape(c) for c in letters) + "]"      # re.escape: '-' and '*' are safe inside [...]


def to_regex(tokens, units):
    return "".join(token_to_regex(t, units) for t in tokens)


# ---------------------------------------------------------- the individual -
class Individual:
    """start = first alignment column covered; tokens = one frozenset per column."""

    def __init__(self, start, tokens):
        self.start, self.tokens = start, list(tokens)
        self.fit = None

    def trimmed(self, n_units):
        """Drop wildcards at the ends (they never change what matches)."""
        full = frozenset(range(n_units))
        s, t = self.start, self.tokens[:]
        while len(t) > 1 and t[0] == full:
            t.pop(0)
            s += 1
        while len(t) > 1 and t[-1] == full:
            t.pop()
        return Individual(s, t)


# ----------------------------------------------------------------- scoring -
def scramble(seq, rng):
    letters = list(seq)
    rng.shuffle(letters)
    return "".join(letters)


def prf(regex, positives, negatives):
    """precision, recall, F1 of  re.search(regex, seq)  as a positive call."""
    rx = re.compile(regex)
    tp = sum(1 for s in positives if rx.search(s))
    fp = sum(1 for s in negatives if rx.search(s))
    fn = len(positives) - tp
    prec = tp / (tp + fp) if tp + fp else 0.0
    rec = tp / (tp + fn) if tp + fn else 0.0
    f1 = 2 * prec * rec / (prec + rec) if prec + rec else 0.0
    return prec, rec, f1


class Learner:
    """Genetic algorithm that searches for the shortest regex that matches the
    positive sequences but not scrambled copies of them (scoring: see the module docstring)."""
    def __init__(self, positives, units, rng, pop=60, generations=60):
        self.pos = positives
        self.units = units
        self.rng = rng
        self.pop_size, self.generations = pop, generations
        self.L = len(positives[0])
        self.unit_of = {a: i for i, u in enumerate(units) for a in u}
        self.n_units = len(units)
        self.full = frozenset(range(self.n_units))
        self.neg = [scramble(s, rng) for s in positives]   # fixed training negatives
        # units seen in each column of the positives: the GA's raw material
        self.seen = [frozenset(self.unit_of[s[c]] for s in positives) for c in range(self.L)]

    # --- fitness -----------------------------------------------------------
    def fitness(self, ind):
        if ind.fit is None:
            rx = to_regex(ind.tokens, self.units)
            ind.fit = prf(rx, self.pos, self.neg)[2] - LENGTH_PENALTY * len(ind.tokens)
        return ind.fit

    # --- starting population ----------------------------------------------
    def random_individual(self):
        """A random window of 3-8 columns; each token = units seen in that
        column, or a wildcard if the column is very variable."""
        w = self.rng.randint(3, 8)
        start = self.rng.randint(0, self.L - w)
        toks = [self.seen[c] if len(self.seen[c]) <= 4 else self.full
                for c in range(start, start + w)]
        return Individual(start, toks).trimmed(self.n_units)

    # --- variation ---------------------------------------------------------
    def mutate(self, ind):
        """Return a mutated copy of `ind`: widen, narrow or wildcard one token,
        or shrink/extend the regex window by one column."""
        rng = self.rng
        start, toks = ind.start, ind.tokens[:]
        move = rng.choice(["add", "drop", "wild", "seen", "trim_l", "trim_r", "ext_l", "ext_r"])
        i = rng.randrange(len(toks))
        if move == "add":                       # let one more unit into a token
            toks[i] = toks[i] | {rng.randrange(self.n_units)}
        elif move == "drop" and len(toks[i]) > 1:   # remove a unit from a token
            toks[i] = toks[i] - {rng.choice(sorted(toks[i]))}
        elif move == "wild":                    # token -> '.'
            toks[i] = self.full
        elif move == "seen":                    # token -> everything seen in that column
            toks[i] = self.seen[start + i]
        elif move == "trim_l" and len(toks) > 1:
            toks.pop(0); start += 1
        elif move == "trim_r" and len(toks) > 1:
            toks.pop()
        elif move == "ext_l" and start > 0:
            start -= 1; toks.insert(0, self.seen[start])
        elif move == "ext_r" and start + len(toks) < self.L:
            toks.append(self.seen[start + len(toks)])
        return Individual(start, toks).trimmed(self.n_units)

    def crossover(self, a, b):
        """Column-wise mix of two parents over the columns both cover."""
        lo, hi = max(a.start, b.start), min(a.start + len(a.tokens), b.start + len(b.tokens))
        if hi <= lo:
            return Individual(a.start, a.tokens)
        toks = []
        for c in range(lo, hi):
            parent = a if self.rng.random() < 0.5 else b
            toks.append(parent.tokens[c - parent.start])
        return Individual(lo, toks).trimmed(self.n_units)

    # --- the GA loop ---------------------------------------------------------
    def run(self):
        """Evolve the population for `generations` rounds (elitism, tournament
        selection, crossover, mutation) and return the pruned best individual."""
        rng = self.rng
        # seed with the "consensus of everything seen" windows plus random ones
        pop = [self.random_individual() for _ in range(self.pop_size)]
        best = max(pop, key=self.fitness)
        for _ in range(self.generations):
            pop.sort(key=self.fitness, reverse=True)
            elite = pop[:self.pop_size // 5]            # keep the best 20 %
            children = list(elite)
            while len(children) < self.pop_size:
                # tournament selection of two parents
                p1 = max(rng.sample(pop, 3), key=self.fitness)
                p2 = max(rng.sample(pop, 3), key=self.fitness)
                child = self.crossover(p1, p2) if rng.random() < 0.4 else p1
                if rng.random() < 0.9:
                    child = self.mutate(child)
                children.append(child)
            pop = children
            cand = max(pop, key=self.fitness)
            if self.fitness(cand) > self.fitness(best):
                best = cand
        return self.prune(best)

    def prune(self, ind):
        """Final greedy clean-up: turn a column into a wildcard whenever the
        training score does not get worse (wildcards at the ends then vanish,
        so the regex gets shorter)."""
        improved = True
        while improved:
            improved = False
            for i in range(len(ind.tokens)):
                if len(ind.tokens) == 1:
                    break
                if ind.tokens[i] == self.full:
                    continue                     # already a wildcard: nothing to try
                toks = ind.tokens[:]
                toks[i] = self.full              # try making column i a wildcard
                cand = Individual(ind.start, toks).trimmed(self.n_units)
                if self.fitness(cand) >= self.fitness(ind):
                    ind, improved = cand, True
                    break
        return ind


# --------------------------------------------------------------- top level -
def learn(train, units, rng, pop=60, generations=60):
    """Learn from a list of training sequences. Returns (regex, individual)."""
    ind = Learner(train, units, rng, pop, generations).run()
    return to_regex(ind.tokens, units), ind


def evaluate(regex, test_pos, rng):
    """Precision/recall/F1 on held-out positives vs an equal number of fresh scrambles."""
    neg = [scramble(s, rng) for s in test_pos]
    return prf(regex, test_pos, neg)


def split_by_fold(seqs, fold, rng):
    seqs = seqs[:]
    rng.shuffle(seqs)
    k = min(len(seqs) - 1, max(1, int(round(fold * len(seqs)))))      # at least one sequence on each side
    return seqs[:k], seqs[k:]


def cross_validate(seqs, units, k, rng, pop=60, generations=60):
    """k-fold CV over the positives; returns list of (regex, prec, rec, f1)."""
    seqs = seqs[:]
    rng.shuffle(seqs)
    out = []
    for f in range(k):
        test = seqs[f::k]
        train = [s for i, s in enumerate(seqs) if i % k != f]
        rx, _ = learn(train, units, rng, pop, generations)
        out.append((rx,) + evaluate(rx, test, rng))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("HOW IT WORKS")[0])
    ap.add_argument("--alignment", required=True,
                    help="FASTA of equal-length aligned sequences (a gap '-' or X is treated as one more letter)")
    ap.add_argument("--classes", default=DEFAULT_CLASSES,
                    help="comma-separated equivalence classes, or 'none' (default %(default)s)")
    ap.add_argument("--fold", type=float, default=0.8, help="training fraction for the single split")
    ap.add_argument("--cv", type=int, default=0, help="if >1: k-fold cross validation instead")
    ap.add_argument("--pop", type=int, default=60)
    ap.add_argument("--generations", type=int, default=60)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()

    seqs = [s for _, s in read_fasta_nonempty(a.alignment)]
    if len({len(s) for s in seqs}) != 1:
        sys.exit("error: all sequences must have the same length (they are alignment rows)")
    if len(seqs) < 2:
        sys.exit("error: need at least 2 sequences (one to train on, one to test on)")
    if not 0 < a.fold < 1:
        ap.error("--fold must be between 0 and 1 (e.g. 0.8)")
    if a.cv > len(seqs):
        ap.error("--cv %d is larger than the number of sequences (%d)" % (a.cv, len(seqs)))
    extra = "".join(sorted(set("".join(seqs)) - set(AMINO)))
    try:
        units = make_units(a.classes, extra)
    except ValueError as e:
        sys.exit("error: %s" % e)
    if extra:
        print("note: besides the 20 amino acids the alignment contains %s; each is treated as one more letter"
              % " ".join(repr(c) for c in extra))
    rng = random.Random(a.seed)
    print("%d sequences x %d columns; units: %s" % (len(seqs), len(seqs[0]), " ".join(units)))
    if a.cv > 1:
        rows = cross_validate(seqs, units, a.cv, rng, a.pop, a.generations)
        for i, (rx, p, r, f) in enumerate(rows, 1):
            print("fold %d: %-28s len %2d  precision %.3f  recall %.3f  F1 %.3f" %
                  (i, rx, regex_len(rx), p, r, f))
        n = len(rows)
        print("MEAN  precision %.3f  recall %.3f  F1 %.3f" %
              tuple(sum(r[j] for r in rows) / n for j in (1, 2, 3)))
    else:
        train, test = split_by_fold(seqs, a.fold, rng)
        rx, _ = learn(train, units, rng, a.pop, a.generations)
        tr = prf(rx, train, [scramble(s, rng) for s in train])
        te = evaluate(rx, test, rng)
        print("regex: %s   (length %d)" % (rx, regex_len(rx)))
        print("train (%d seqs) precision %.3f recall %.3f F1 %.3f" % ((len(train),) + tr))
        print("test  (%d seqs) precision %.3f recall %.3f F1 %.3f" % ((len(test),) + te))


def regex_len(rx):
    """Number of positions in a regex made of letters, '.', escaped symbols and [..] classes."""
    return len(re.findall(r"\[(?:\\.|[^\]\\])+\]|\\.|[^\[\]\\]", rx))


if __name__ == "__main__":
    main()
