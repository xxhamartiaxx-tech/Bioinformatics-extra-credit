#!/usr/bin/env python3
"""PP1 - Align a DNA sequence to a protein sequence through the forward
translation frames of the DNA.

Model
-----
A DNA position i (1-based, = number of nucleotides consumed) marks the *end* of
a codon.  The reading frame of that codon is determined by i mod 3, so a
diagonal move (i-3, j-1) -> (i, j) stays in one frame.  Three Gotoh-style
states are kept for every (i, j):

  M[i][j]  codon ending at i is aligned to residue j
  X[i][j]  codon ending at i is aligned to a gap in the protein
           (extra codon in the DNA, within frame, affine penalty)
  Y[i][j]  residue j is aligned to a gap in the DNA (missing codon, affine)

In addition, a *frame jump* lets an alignment continue in a different reading
frame: from a codon ending at i' (i' mod 3 != i mod 3) straight to a codon
ending at i, skipping the i-3-i' intervening nucleotides.  The penalty is
  frame_open + frame_extend * (skipped nucleotides)
With frame_extend == 0 the penalty is independent of the skipped length (the
base assignment: frameshifts and introns cost the same however long they are);
frame_extend > 0 gives the affine "bonus" variant.  A running maximum per
(frame class, protein column) makes the jump O(1) per cell, so the whole DP
is O(n*m).

Modes: local (Smith-Waterman-like) and global (both sequences end to end;
up to two leading / trailing nucleotides are free because they cannot form a
codon).

Scoring: any NCBI-format matrix file (BLOSUM62 default).  Gap cost of a gap of
length L (in residues / codons) is  gap_open + gap_extend * L  (BLAST style).
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from bioutil import read_fasta_nonempty, read_matrix, find_matrix, translate, CODON_TABLE  # noqa: E402

NEG = -10 ** 9
EPS = 1e-9


class Alignment:
    """One finished DNA-protein alignment: score, coordinates and a list of columns.
    Column types: M codon aligned to a residue, X codon without residue, Y residue without codon, J frame jump."""
    def __init__(self, score, columns, dna_start, dna_end, prot_start, prot_end, mode, dna=""):
        self.dna = dna
        self.score = score
        self.columns = columns          # list of dicts, see _build_columns
        self.dna_start, self.dna_end = dna_start, dna_end      # 1-based inclusive
        self.prot_start, self.prot_end = prot_start, prot_end  # 1-based inclusive
        self.mode = mode

    def stats(self):
        """Counts of aligned codons, identities, positive-scoring pairs, gaps and frame jumps."""
        m = [c for c in self.columns if c["t"] == "M"]
        ident = sum(1 for c in m if c["aa"] == c["res"])
        pos = sum(1 for c in m if c["s"] > 0)
        return dict(matches=len(m), identities=ident, positives=pos,
                    codon_gaps=sum(1 for c in self.columns if c["t"] == "X"),
                    residue_gaps=sum(1 for c in self.columns if c["t"] == "Y"),
                    frame_jumps=sum(1 for c in self.columns if c["t"] == "J"))

    def exons(self):
        """Contiguous DNA segments (1-based inclusive) separated by frame jumps."""
        segs, cur = [], None
        for c in self.columns:
            if c["t"] == "J":
                if cur:
                    segs.append(cur)
                cur = None
            elif c["t"] in "MX":
                if cur is None:
                    cur = [c["d0"], c["d1"], c["d0"] % 3]
                cur[1] = c["d1"]
        if cur:
            segs.append(cur)
        return [(a, b, ((a - 1) % 3) + 1) for a, b, _ in segs]


def align(dna, prot, matrix, gap_open=11, gap_extend=1, frame_open=12,
          frame_extend=0, mode="local"):
    """Return the best Alignment (or None if nothing scores > 0 in local mode)."""
    n, m = len(dna), len(prot)
    local = mode == "local"
    go1 = gap_open + gap_extend        # cost of first gap position
    ge = gap_extend
    fgo, fge = frame_open, frame_extend

    aa = [None] * (n + 1)              # amino acid of codon ending at i
    for i in range(3, n + 1):
        aa[i] = CODON_TABLE.get(dna[i - 3:i], "X")
    srow = {}                          # amino acid -> scores vs each protein column

    def srow_for(a):
        r = srow.get(a)
        if r is None:
            r = [0] + [matrix.get((a, p), matrix.get((a, "X"), -4)) for p in prot]
            srow[a] = r
        return r

    M = [[NEG] * (m + 1) for _ in range(n + 1)]
    X = [[NEG] * (m + 1) for _ in range(n + 1)]
    Y = [[NEG] * (m + 1) for _ in range(n + 1)]
    if not local:
        for i0 in range(min(3, n + 1)):
            M[i0][0] = 0
        for i0 in range(min(3, n + 1)):          # leading residue gaps
            for j in range(1, m + 1):
                Y[i0][j] = max(M[i0][j - 1] - go1, Y[i0][j - 1] - ge)
        for i in range(3, n + 1):                # leading codon gaps
            X[i][0] = max(M[i - 3][0] - go1, X[i - 3][0] - ge)

    # bestV[c][j] = max over processed rows i' (i' % 3 == c, i' >= 3) of
    #               max(M,Y)[i'][j] + fge*i'
    bestV = [[NEG] * (m + 1) for _ in range(3)]
    best_score, best_end = (0, None) if local else (NEG, None)

    for i in range(3, n + 1):
        ip = i - 3
        if ip >= 3:
            c = ip % 3
            bv, Mp, Yp = bestV[c], M[ip], Y[ip]
            add = fge * ip
            for j in range(1, m + 1):
                v = Mp[j] if Mp[j] > Yp[j] else Yp[j]
                if v > NEG // 2:
                    v += add
                    if v > bv[j]:
                        bv[j] = v
        c1, c2 = (i + 1) % 3, (i + 2) % 3          # frame classes != i % 3
        b1, b2 = bestV[c1], bestV[c2]
        jump_off = fgo + fge * ip
        sc = srow_for(aa[i])
        Mi, Xi, Yi = M[i], X[i], Y[i]
        Mp, Xp, Yp = M[ip], X[ip], Y[ip]
        for j in range(1, m + 1):
            # --- M
            prev = Mp[j - 1]
            t = Xp[j - 1]
            if t > prev:
                prev = t
            t = Yp[j - 1]
            if t > prev:
                prev = t
            if j >= 2:
                t = b1[j - 1]
                if t < b2[j - 1]:
                    t = b2[j - 1]
                if t > NEG // 2:
                    t -= jump_off
                    if t > prev:
                        prev = t
            if local and prev < 0:
                prev = 0
            if prev > NEG // 2:
                Mi[j] = prev + sc[j]
            # --- X (codon vs gap)
            a = Mp[j] - go1
            b = Xp[j] - ge
            Xi[j] = a if a > b else b
            # --- Y (residue vs gap), same i
            a = Mi[j - 1] - go1
            b = Yi[j - 1] - ge
            Yi[j] = a if a > b else b
            if local:
                if Mi[j] > best_score:
                    best_score, best_end = Mi[j], (i, j)
    if not local:
        for i in range(max(3, n - 2), n + 1):
            for st, arr in (("M", M), ("X", X), ("Y", Y)):
                if arr[i][m] > best_score:
                    best_score, best_end = arr[i][m], (st, i, m)
        # alignment may also end with only residue gaps at rows i<3 (tiny n)
        if best_end is None:
            return None
        st, i, j = best_end
    else:
        if best_end is None:
            return None
        st = "M"
        i, j = best_end

    # ---------------- traceback (recompute predecessors) ----------------
    cols = []
    end_i, end_j = i, j
    while True:
        if st == "M":
            if j == 0:                      # global base cell
                break
            s = srow_for(aa[i])[j]
            target = M[i][j] - s
            ip = i - 3
            if local and abs(target) < EPS:
                cols.append(dict(t="M", d0=i - 2, d1=i, aa=aa[i], res=prot[j - 1], s=s))
                i, j = ip, j - 1
                break
            cols.append(dict(t="M", d0=i - 2, d1=i, aa=aa[i], res=prot[j - 1], s=s))
            if ip >= 0 and abs(M[ip][j - 1] - target) < EPS:
                st, i, j = "M", ip, j - 1
            elif ip >= 0 and abs(X[ip][j - 1] - target) < EPS:
                st, i, j = "X", ip, j - 1
            elif ip >= 0 and abs(Y[ip][j - 1] - target) < EPS:
                st, i, j = "Y", ip, j - 1
            else:
                found = False
                for i2 in range(ip - 1, 2, -1):
                    if i2 % 3 == i % 3:
                        continue
                    for st2, arr in (("M", M), ("Y", Y)):
                        if abs(arr[i2][j - 1] - (fgo + fge * (ip - i2)) - target) < EPS and j - 1 >= 1:
                            cols.append(dict(t="J", skipped=ip - i2, d0=i2 + 1, d1=ip))
                            st, i, j = st2, i2, j - 1
                            found = True
                            break
                    if found:
                        break
                if not found:
                    if local and abs(target) < EPS:
                        break
                    raise RuntimeError("traceback failed at M %d %d" % (i, j))
        elif st == "X":
            cols.append(dict(t="X", d0=i - 2, d1=i, aa=aa[i], res="-", s=0))
            ip = i - 3
            v = X[i][j]
            if abs(M[ip][j] - go1 - v) < EPS:
                st, i = "M", ip
            else:
                st, i = "X", ip
        else:  # Y
            cols.append(dict(t="Y", d0=i + 1, d1=i, aa="-", res=prot[j - 1], s=0))
            v = Y[i][j]
            if abs(M[i][j - 1] - go1 - v) < EPS:
                st, j = "M", j - 1
            else:
                st, j = "Y", j - 1
    cols.reverse()
    d_start = next(c for c in cols if c["t"] in "MX")["d0"]
    n_res = sum(1 for c in cols if c["t"] in "MY")
    return Alignment(best_score, cols, d_start, end_i, end_j - n_res + 1, end_j, mode, dna)


def format_alignment(aln, dna_name="DNA", prot_name="Protein", width_cols=20):
    """Pairs-of-lines blocks: DNA codons / translation / match / protein."""
    cells = []
    for c in aln.columns:
        t = c["t"]
        if t == "M":
            mark = "|" if c["aa"] == c["res"] else (":" if c["s"] > 0 else " ")
            cells.append((aln.dna[c["d0"] - 1:c["d1"]], " %s " % c["aa"], " %s " % mark,
                          " %s " % c["res"], c["d0"], c["d1"], True))
        elif t == "X":
            cells.append((aln.dna[c["d0"] - 1:c["d1"]], " %s " % c["aa"], "   ", " - ", c["d0"], c["d1"], True))
        elif t == "Y":
            cells.append(("---", "   ", "   ", " %s " % c["res"], None, None, True))
        else:
            lab = "[%dnt]" % c["skipped"]
            cells.append((lab, "~" * len(lab), " " * len(lab), "~" * len(lab), c["d0"], c["d1"], False))
    out = []
    lab_w = max(len(dna_name), len(prot_name), 10) + 1
    dpos = aln.dna_start
    ppos = aln.prot_start
    for b in range(0, len(cells), width_cols):
        blk = cells[b:b + width_cols]
        d_line = (dna_name + " " * lab_w)[:lab_w] + "%6d " % dpos
        t_line = ("translation" + " " * lab_w)[:lab_w] + " " * 7
        m_line = " " * (lab_w + 7)
        p_line = (prot_name + " " * lab_w)[:lab_w] + "%6d " % ppos
        f_line = ("frame" + " " * lab_w)[:lab_w] + " " * 7
        for dl, tl, ml, pl, d0, d1, is_codon in blk:
            w = max(len(dl), len(tl), len(ml), len(pl))
            d_line += dl.ljust(w) + " "
            t_line += tl.ljust(w) + " "
            m_line += ml.ljust(w) + " "
            p_line += pl.ljust(w) + " "
            fr = (" %d " % (((d0 - 1) % 3) + 1)) if (d0 and is_codon and dl != "---") else " " * 3
            f_line += fr.ljust(w) + " "
        last_d = [x for x in blk if x[5] is not None]
        if last_d:
            d_line += "%6d" % last_d[-1][5]
            dpos = last_d[-1][5] + 1
        nres = sum(1 for x in blk if x[3].strip() not in ("-",) and x[6])
        ppos += nres
        p_line += "%6d" % (ppos - 1)
        out += [d_line.rstrip(), f_line.rstrip(), t_line.rstrip(), m_line.rstrip(), p_line.rstrip(), ""]
    return "\n".join(out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dna", required=True, help="FASTA file with one DNA sequence")
    ap.add_argument("--protein", required=True, help="FASTA file with one protein sequence")
    ap.add_argument("--matrix", default="BLOSUM62", help="NCBI-format matrix file or name in data/matrices")
    ap.add_argument("--mode", choices=["local", "global", "both"], default="local")
    ap.add_argument("--gap-open", type=float, default=11)
    ap.add_argument("--gap-extend", type=float, default=1)
    ap.add_argument("--frame-open", type=float, default=12, help="penalty for changing reading frame")
    ap.add_argument("--frame-extend", type=float, default=0,
                    help="per-nucleotide penalty for the skipped region; 0 = length independent")
    ap.add_argument("--width", type=int, default=20, help="columns (codons) per block")
    a = ap.parse_args(argv)

    dna_rec = read_fasta_nonempty(a.dna)[0]
    prot_rec = read_fasta_nonempty(a.protein)[0]
    dna, prot = dna_rec[1].replace("U", "T"), prot_rec[1].replace("*", "")      # RNA input is read as DNA
    matrix = read_matrix(find_matrix(a.matrix))
    modes = ["local", "global"] if a.mode == "both" else [a.mode]
    for mode in modes:
        aln = align(dna, prot, matrix, a.gap_open, a.gap_extend, a.frame_open, a.frame_extend, mode)
        print("=" * 78)
        print("%s alignment of %s (%d nt) with %s (%d aa); matrix %s" %
              (mode.upper(), dna_rec[0].split()[0], len(dna), prot_rec[0].split()[0], len(prot), a.matrix))
        if aln is None:
            print("no positive-scoring alignment")
            continue
        st = aln.stats()
        print("score %.1f   DNA %d-%d   protein %d-%d" % (aln.score, aln.dna_start, aln.dna_end,
                                                         aln.prot_start, aln.prot_end))
        print("matches %d  identities %d (%.1f%%)  positives %d  codon gaps %d  residue gaps %d  frame jumps %d" %
              (st["matches"], st["identities"], 100.0 * st["identities"] / max(1, st["matches"]),
               st["positives"], st["codon_gaps"], st["residue_gaps"], st["frame_jumps"]))
        print("segments (DNA start-end, frame): " + "; ".join("%d-%d (f%d)" % e for e in aln.exons()))
        print()
        print(format_alignment(aln, "DNA", "Protein", a.width))


if __name__ == "__main__":
    main()
