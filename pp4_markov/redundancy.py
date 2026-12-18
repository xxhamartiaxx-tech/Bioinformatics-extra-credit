"""Redundancy filter used to pick training sequences that are NOT similar.

BLAST is not available here, so we use a small, documented approximation:

 1. SEED  - index every word (DNA: 8-mers, protein: 3-mers) of the accepted
            sequences.  A new sequence looks up its own words; each hit votes
            for a *diagonal* (position in new sequence - position in old one).
 2. EXTEND - for the best few diagonals with at least `min_hits` votes we
            compare the two sequences along the diagonal WITHOUT gaps and slide
            a window (DNA 100 nt, protein 60 aa); the largest fraction of
            identical positions in any window is the similarity score.
 3. A new sequence is rejected if its score against any accepted sequence is
    >= the threshold (DNA 0.50, protein 0.30).  DNA is also checked on the
    reverse-complement strand.

Limits (stated honestly in the report): the ungapped windows can miss a distant
homolog whose conserved blocks are shorter than a window or are broken by
gaps, so 'identity' here is a *local ungapped* identity, a lower bound on what
a gapped aligner would report.
"""
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from bioutil import revcomp  # noqa: E402


def window_identity(q, s, diag, window):
    """Best fraction of identical letters in any `window`-long stretch of the
    ungapped diagonal  q[i] <-> s[i - diag]."""
    lo = max(0, diag)
    hi = min(len(q), len(s) + diag)
    if hi - lo < window // 2:
        return 0.0
    same = [1 if q[i] == s[i - diag] else 0 for i in range(lo, hi)]
    w = min(window, len(same))
    cur = sum(same[:w])
    best = cur
    for i in range(w, len(same)):               # slide the window one letter at a time
        cur += same[i] - same[i - w]
        best = max(best, cur)
    return best / w


class RedundancyFilter:
    """Keeps only sequences that are not too similar to any sequence kept earlier
    (a simple stand-in for BLAST; see the module docstring).  Use try_add()."""
    def __init__(self, kind):
        if kind == "dna":
            self.word, self.window, self.threshold, self.min_hits, self.both = 8, 100, 0.50, 3, True
        else:
            self.word, self.window, self.threshold, self.min_hits, self.both = 3, 60, 0.30, 3, False
        self.max_postings = 150      # words more common than this (low complexity) carry no information
        self.seqs = []
        self.index = defaultdict(list)

    def add(self, seq):
        sid = len(self.seqs)
        self.seqs.append(seq)
        w = self.word
        for i in range(len(seq) - w + 1):
            self.index[seq[i:i + w]].append((sid, i))

    def _score_one_strand(self, q):
        """(best identity, id of the most similar accepted sequence)."""
        votes = defaultdict(int)
        w = self.word
        for i in range(len(q) - w + 1):
            hits = self.index.get(q[i:i + w], ())
            if len(hits) > self.max_postings:
                continue
            for sid, j in hits:
                votes[(sid, i - j)] += 1
        best, best_id = 0.0, -1
        top = sorted((v, k) for k, v in votes.items() if v >= self.min_hits)[-8:]
        for _, (sid, diag) in top:               # extend only the 8 best diagonals
            ident = window_identity(q, self.seqs[sid], diag, self.window)
            if ident > best:
                best, best_id = ident, sid
        return best, best_id

    def max_similarity(self, seq):
        """Highest local identity between `seq` and any kept sequence, and that sequence's id
        (for DNA both strands are tried)."""
        best, best_id = self._score_one_strand(seq)
        if self.both:
            b2, id2 = self._score_one_strand(revcomp(seq))
            if b2 > best:
                best, best_id = b2, id2
        return best, best_id

    def try_add(self, seq):
        """Accept `seq` if it is not too similar to anything accepted so far.
        Returns (accepted, similarity, id_of_closest)."""
        sim, sid = self.max_similarity(seq)
        if sim >= self.threshold:
            return False, sim, sid
        self.add(seq)
        return True, sim, sid
