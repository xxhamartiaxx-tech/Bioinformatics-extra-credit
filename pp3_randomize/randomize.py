#!/usr/bin/env python3
"""PP3 - randomize a sequence while preserving its k-mer (word) content.

Three methods
-------------
sampling-with     Build the new sequence letter by letter.  Each new letter is drawn
                  with the probability seen in the original sequence after the same
                  (k-1) previous letters.  The original k-mer counts are only
                  reproduced on average ("sampling WITH replacement").
sampling-without  Same, but every k-mer that is used is removed from an "urn", so
                  no k-mer is used more often than in the original ("WITHOUT
                  replacement").  Much closer to the original, but it can get stuck
                  (no unused k-mer fits) so it is still not guaranteed exact.
euler             EXACT.  Words are the edges of a graph whose nodes are (k-1)-mers.
                  The original sequence is one path that uses every edge once (an
                  Eulerian path).  Any other Eulerian path from the same start node
                  to the same end node is a new sequence with identical k-mer counts.
                  We pick a random one (Altschul & Erickson 1985 idea, see below).

Works for any alphabet (letters and digits).  FASTA in, FASTA out.
"""
import argparse
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from bioutil import read_fasta_nonempty, write_fasta, kmer_counts  # noqa: E402


# --------------------------------------------------------------------------
# Method 1 and 2: sampling
# --------------------------------------------------------------------------
def successor_table(seq, k):
    """For every (k-1)-letter context, count the letters that follow it.

    Returns {context: {letter: count}}.  For k = 1 the context is the empty string,
    so the table is just the letter composition."""
    table = {}
    for i in range(len(seq) - k + 1):
        context, letter = seq[i:i + k - 1], seq[i + k - 1]
        table.setdefault(context, {})
        table[context][letter] = table[context].get(letter, 0) + 1
    return table


def draw(counts, rng):
    """Pick a key of the dict `counts` with probability proportional to its value."""
    r = rng.random() * sum(counts.values())
    for key, c in counts.items():
        r -= c
        if r < 0:
            return key
    return key  # numerical safety


def sample_sequence(seq, k, rng, replacement):
    """Randomize by sampling.  replacement=True  -> counts stay fixed.
                               replacement=False -> counts shrink as letters are used."""
    table = successor_table(seq, k)
    if not replacement:  # work on a copy because we will decrement
        table = {c: dict(d) for c, d in table.items()}
    composition = {}
    for ch in seq:
        composition[ch] = composition.get(ch, 0) + 1

    # start: a random first k-1 letters taken from a random k-mer position
    start = rng.randrange(len(seq) - k + 1)
    out = list(seq[start:start + k - 1])
    while len(out) < len(seq):
        context = "".join(out[len(out) - (k - 1):]) if k > 1 else ""
        options = table.get(context)
        options = {l: c for l, c in options.items() if c > 0} if options else None
        if options:
            letter = draw(options, rng)
            if not replacement:
                table[context][letter] -= 1
        else:
            # dead end: nothing in the original follows this context (or the urn is
            # empty for it).  Fall back to the overall letter composition.
            letter = draw(composition, rng)
        out.append(letter)
    return "".join(out)


# --------------------------------------------------------------------------
# Method 3: exact randomization with an Eulerian path
# --------------------------------------------------------------------------
def euler_randomize(seq, k, rng):
    """Random sequence with exactly the same k-mer counts, first and last (k-1)
    letters as `seq`.

    Graph: node = (k-1)-mer, edge = k-mer (from its first k-1 letters to its last
    k-1 letters); the edge's label is its last letter.  The original sequence is an
    Eulerian path from `start` to `end`.

    Random Eulerian path (Altschul-Erickson / BEST theorem):
      1. Every node except `end` must choose one "last exit" edge.  The last exits
         must form a tree pointing to `end`, otherwise the walk could be trapped.
         We draw such a tree with Wilson's loop-erased random walk algorithm.
      2. Every other out-edge of a node is put in random order BEFORE the last exit.
      3. Walk from `start`, always taking the next unused edge of the current node.
    The walk is guaranteed to use every edge exactly once."""
    n = len(seq)
    if n < k:
        raise ValueError("sequence shorter than k")
    # build the edge lists: out_edges[node] = list of letters (one entry per k-mer occurrence)
    out_edges = {}
    for i in range(n - k + 1):
        node, letter = seq[i:i + k - 1], seq[i + k - 1]
        out_edges.setdefault(node, []).append(letter)
    start, end = seq[:k - 1], seq[n - k + 1:]

    def target(node, letter):
        return (node + letter)[1:] if k > 1 else ""

    # ---- step 1: random tree of last exits (Wilson's algorithm) ----
    last_exit = {}                      # node -> letter of its last-exit edge
    in_tree = {end}
    for first in out_edges:
        node = first
        # random walk from `node` until we hit the tree; remembering only the most
        # recent exit of each node erases loops automatically
        while node not in in_tree:
            letter = rng.choice(out_edges[node])     # parallel edges weigh more
            last_exit[node] = letter
            node = target(node, letter)
        # now retrace the loop-erased path and add it to the tree
        node = first
        while node not in in_tree:
            in_tree.add(node)
            node = target(node, last_exit[node])

    # ---- step 2: order the remaining edges, last exit goes last ----
    order = {}
    for node, letters in out_edges.items():
        letters = list(letters)
        if node != end:
            letters.remove(last_exit[node])          # removes ONE copy of that edge
        rng.shuffle(letters)
        if node != end:
            letters.append(last_exit[node])
        order[node] = letters

    # ---- step 3: walk ----
    used = {node: 0 for node in order}
    out = list(start)
    node = start
    while used.get(node, 0) < len(order.get(node, [])):
        letter = order[node][used[node]]
        used[node] += 1
        out.append(letter)
        node = target(node, letter)
    result = "".join(out)
    assert len(result) == n, "Euler walk did not use every k-mer (bug)"
    return result


# --------------------------------------------------------------------------
# Reporting k-mer content
# --------------------------------------------------------------------------
def compare_counts(original, others, k):
    """Return rows (kmer, original count, count in each other) and L1 distances."""
    c0 = kmer_counts(original, k)
    cs = [kmer_counts(o, k) for o in others]
    words = set(c0)
    for c in cs:
        words |= set(c)
    rows = [(w, c0.get(w, 0), [c.get(w, 0) for c in cs]) for w in words]
    rows.sort(key=lambda r: (-r[1], r[0]))
    l1 = [sum(abs(c0.get(w, 0) - c.get(w, 0)) for w in words) for c in cs]
    return rows, l1


SHORT = {"sampling-with": "samp-with", "sampling-without": "samp-without", "euler": "euler"}


def print_table(rows, l1, names, k, top, fh):
    """Write original and randomized counts of the most frequent words, then the total
    absolute difference per method (0 = exact match)."""
    names = [SHORT[n] for n in names]
    fh.write("# %d-mer content (original vs randomized); %d distinct words in total\n" % (k, len(rows)))
    fh.write("# %-*s %9s" % (k + 1, "word", "original") + "".join(" %12s" % n[:12] for n in names) + "\n")
    for w, c0, cs in rows[:top]:
        fh.write("  %-*s %9d" % (k + 1, w, c0) + "".join(" %12d" % c for c in cs) + "\n")
    if len(rows) > top:
        fh.write("  ... %d more words (use --counts FILE for the full table)\n" % (len(rows) - top))
    fh.write("# sum |original - randomized| over all words: " +
             ", ".join("%s=%d" % (n, d) for n, d in zip(names, l1)) + "   (0 = exact match)\n")


METHODS = ["sampling-with", "sampling-without", "euler"]


def randomize(seq, k, method, rng):
    if method == "sampling-with":
        return sample_sequence(seq, k, rng, True)
    if method == "sampling-without":
        return sample_sequence(seq, k, rng, False)
    return euler_randomize(seq, k, rng)


def main(argv=None):
    ap = argparse.ArgumentParser(description="k-mer preserving sequence randomization")
    ap.add_argument("fasta", help="input FASTA (every record is randomized)")
    ap.add_argument("-k", type=int, default=2, help="word length, 1..6 or more (default 2)")
    ap.add_argument("--method", choices=METHODS + ["all"], default="all")
    ap.add_argument("-o", "--output", help="output FASTA (default: standard output)")
    ap.add_argument("--seed", type=int, help="random seed for reproducible output")
    ap.add_argument("--top", type=int, default=15, help="rows of the k-mer table shown (default 15)")
    ap.add_argument("--counts", help="write the complete k-mer comparison table to this file")
    ap.add_argument("--quiet", action="store_true", help="do not print the k-mer table")
    a = ap.parse_args(argv)
    if a.k < 1:
        ap.error("k must be at least 1")

    rng = random.Random(a.seed)
    methods = METHODS if a.method == "all" else [a.method]
    out_records, full = [], []
    for name, seq in read_fasta_nonempty(a.fasta):
        if len(seq) < a.k:
            sys.exit("record %s is shorter than k=%d" % (name, a.k))
        new = [randomize(seq, a.k, m, rng) for m in methods]
        for m, s in zip(methods, new):
            out_records.append(("%s |%s k=%d" % (name.split()[0], m, a.k), s))
        rows, l1 = compare_counts(seq, new, a.k)
        if not a.quiet:
            sys.stderr.write("\n## record %s (length %d)\n" % (name.split()[0], len(seq)))
            print_table(rows, l1, methods, a.k, a.top, sys.stderr)
        full.append((name, rows, l1))
    write_fasta(out_records, a.output)
    if a.counts:
        with open(a.counts, "w") as fh:
            for name, rows, l1 in full:
                fh.write("## %s\n" % name)
                print_table(rows, l1, methods, a.k, len(rows), fh)


if __name__ == "__main__":
    main()
