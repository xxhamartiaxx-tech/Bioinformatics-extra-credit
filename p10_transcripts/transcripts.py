#!/usr/bin/env python3
"""P10 - find the spliced transcript with the longest open reading frame.

Task: given a DNA sequence, remove introns (segments that BEGIN with a donor
motif and END with an acceptor motif, both inclusive) so that the spliced
sequence contains the longest ORF (ATG ... first in-frame stop, no stop codon
in between, also not across splice junctions).

The assignment literally says introns begin with AG and end with GT, so those
are the defaults.  Real genes use GT...AG, so both motifs are parameters.

Algorithm (dynamic programming, no brute force)
------------------------------------------------
Walk along the genomic sequence from left to right.  At each position we can
  (a) "consume" the next nucleotide as part of the coding sequence, or
  (b) if an intron may start here, jump over it to the nucleotide after its end.
While reading we keep a *buffer* = the 0, 1 or 2 nucleotides of the current,
unfinished codon.  The buffer is what lets a codon span a splice junction:
the nucleotides before and after the intron are simply joined in the buffer.

  best[pos][buffer] = the largest number of further sense codons we can read
                      starting at genomic position `pos` with that buffer,
                      before an in-frame STOP ends the ORF (-infinity if no
                      path reaches a stop).

best[] is filled from right to left, so each entry only looks at entries
further right.  The answer is the best ATG start s:  1 + best[s+3][""].
A traceback re-derives the exons and introns that achieve it.

Cost:  positions L  x  ~21 buffers  x  (1 + introns that can start there)
       -> O(L * 21 * I).  For random DNA I is about (max_len-min_len)/16
       (one 2-nt motif every 16 bases), so 1 kb of DNA is a fraction of a second.
Limits: introns are restricted to [min_intron, max_intron] nt (default 30-250,
       which covers ~95% of the introns in the supplied genome) because
       otherwise the number of candidate introns grows with L^2.
       The ATG itself must be contiguous in the genome (a start codon split by
       an intron is not considered).
"""
import argparse
import bisect
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from bioutil import read_fasta_nonempty, write_fasta, CODON_TABLE, STOPS  # noqa: E402

NEG = -10 ** 9          # "no valid path"


def candidate_introns(dna, donor, acceptor, min_len, max_len):
    """Return {start: [end, ...]} (0-based, end inclusive) of every possible intron.

    An intron starts where `donor` starts, ends where `acceptor` ends, and has
    a total length between min_len and max_len.  The two motifs may not overlap.
    """
    if max_len <= 0:
        return {}
    min_len = max(min_len, len(donor) + len(acceptor))
    # all positions where an acceptor motif ENDS
    ends = [i + len(acceptor) - 1 for i in range(len(dna) - len(acceptor) + 1)
            if dna.startswith(acceptor, i)]
    introns = {}
    for d in range(len(dna) - len(donor) + 1):
        if not dna.startswith(donor, d):
            continue
        lo = bisect.bisect_left(ends, d + min_len - 1)
        hi = bisect.bisect_right(ends, d + max_len - 1)
        if hi > lo:
            introns[d] = ends[lo:hi]
    return introns


def buffers_for(dna):
    """All possible partial-codon buffers: '', 1 letter, 2 letters."""
    letters = sorted(set(dna) | set("ACGT"))
    return [""] + letters + [a + b for a in letters for b in letters]


def fill_table(dna, introns, require_stop=True):
    """Right-to-left dynamic programming; returns best[pos][buffer]."""
    L = len(dna)
    bufs = buffers_for(dna)
    best = [None] * (L + 1)
    # at the end of the sequence there is no stop codon: invalid unless the
    # user allows ORFs that run off the end
    best[L] = {b: (NEG if require_stop else 0) for b in bufs}
    for pos in range(L - 1, -1, -1):
        row = {}
        nxt = best[pos + 1]
        for buf in bufs:
            value = NEG
            # (a) read dna[pos] as coding sequence
            nb = buf + dna[pos]
            if len(nb) == 3:                       # a codon is complete
                if nb in STOPS:
                    value = 0                      # ORF ends here
                elif nxt[""] > NEG // 2:
                    value = 1 + nxt[""]            # one more sense codon
            elif nxt[nb] > NEG // 2:
                value = nxt[nb]
            # (b) or jump over an intron that starts here (buffer unchanged)
            for e in introns.get(pos, ()):
                v = best[e + 1][buf]
                if v > value:
                    value = v
            row[buf] = value
        best[pos] = row
    return best


def traceback(dna, introns, best, start):
    """Follow the optimal path from ATG at `start`.

    Returns (coding_positions, stop_positions, introns_used); positions are
    0-based genomic indices in the order they are read.
    """
    L = len(dna)
    read = [start, start + 1, start + 2]           # the ATG
    used = []
    pos, buf = start + 3, ""
    while pos < L:
        target = best[pos][buf]
        # prefer reading on (fewer introns) when it reaches the optimum
        nb = buf + dna[pos]
        if len(nb) == 3:
            v = 0 if nb in STOPS else (1 + best[pos + 1][""] if best[pos + 1][""] > NEG // 2 else NEG)
        else:
            v = best[pos + 1][nb]
        if v == target:
            read.append(pos)
            if len(nb) == 3 and nb in STOPS:
                return read[:-3], read[-3:], used
            buf = "" if len(nb) == 3 else nb
            pos += 1
            continue
        for e in introns.get(pos, ()):
            if best[e + 1][buf] == target:
                used.append((pos, e))
                pos = e + 1
                break
        else:
            raise RuntimeError("traceback failed at %d" % pos)
    return read, [], used                          # ran off the end (no stop)


def longest_orf(dna, donor="AG", acceptor="GT", min_intron=30, max_intron=250,
                require_stop=True):
    """Best spliced ORF, or None.  Returns a dict (see keys below)."""
    dna = dna.upper()
    introns = candidate_introns(dna, donor, acceptor, min_intron, max_intron)
    best = fill_table(dna, introns, require_stop)
    top, top_s = NEG, None
    for s in range(len(dna) - 2):
        if dna[s:s + 3] == "ATG" and best[s + 3][""] > NEG // 2:
            total = 1 + best[s + 3][""]
            if total > top:                        # first (leftmost) wins ties
                top, top_s = total, s
    if top_s is None:
        return None
    coding, stop, used = traceback(dna, introns, best, top_s)
    cds = "".join(dna[p] for p in coding)
    return dict(codons=top, positions=coding, stop_positions=stop, introns=used,
                cds=cds, protein="".join(CODON_TABLE.get(cds[i:i + 3], "X")
                                         for i in range(0, len(cds) - 2, 3)),
                exons=positions_to_segments(coding), start=top_s)


def positions_to_segments(positions):
    """[3,4,5,9,10] -> [(3,5),(9,10)]  (consecutive runs, 0-based inclusive)."""
    segs = []
    for p in positions:
        if segs and p == segs[-1][1] + 1:
            segs[-1][1] = p
        else:
            segs.append([p, p])
    return [tuple(s) for s in segs]


def main(argv=None):
    ap = argparse.ArgumentParser(description="Longest spliced ORF on the forward strand.")
    ap.add_argument("--dna", required=True, help="FASTA file (every record is analysed)")
    ap.add_argument("--donor", default="AG", help="motif at the first bases of an intron (assignment: AG)")
    ap.add_argument("--acceptor", default="GT", help="motif at the last bases of an intron (assignment: GT)")
    ap.add_argument("--min-intron", type=int, default=30)
    ap.add_argument("--max-intron", type=int, default=250, help="0 = no introns (plain longest ORF)")
    ap.add_argument("--allow-open", action="store_true", help="accept ORFs that reach the end without a stop")
    ap.add_argument("--out", help="write protein FASTA here")
    a = ap.parse_args(argv)
    prots = []
    for name, dna in read_fasta_nonempty(a.dna):
        dna = dna.replace("U", "T")                 # RNA input is read as DNA
        r = longest_orf(dna, a.donor, a.acceptor, a.min_intron, a.max_intron, not a.allow_open)
        print("== %s (%d nt)" % (name.split()[0], len(dna)))
        if r is None:
            print("no ORF found")
            continue
        print("longest ORF: %d codons (%d aa), starts at nt %d" % (r["codons"], len(r["protein"]), r["start"] + 1))
        print("exons (1-based):   " + ", ".join("%d-%d" % (s + 1, e + 1) for s, e in r["exons"]))
        print("introns removed:   " + (", ".join("%d-%d (%d nt)" % (s + 1, e + 1, e - s + 1) for s, e in r["introns"]) or "none"))
        print("protein:")
        for i in range(0, len(r["protein"]), 60):
            print("  " + r["protein"][i:i + 60])
        prots.append(("%s_orf %d aa" % (name.split()[0], len(r["protein"])), r["protein"]))
    if a.out:
        write_fasta(prots, a.out)


if __name__ == "__main__":
    main()
