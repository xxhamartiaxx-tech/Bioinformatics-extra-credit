#!/usr/bin/env python3
"""PP2 - n non-intersecting suboptimal local alignments (affine gaps).

Idea (Waterman-Eggert style, as described in class)
---------------------------------------------------
1. Find the best local alignment of the two sequences.
2. Remember every pair of positions (i, j) that it aligned.
3. Re-run the alignment with the score of every remembered pair set to zero
   (a pair that scores 0 can never add anything to a local alignment, so
   the old alignment cannot be found again).
4. Repeat until n alignments were collected (or nothing scores > 0).

The alignment itself is an ordinary Gotoh affine-gap local alignment with
three tables:  M (i aligned to j), X (i aligned to a gap), Y (j aligned to a gap).
A gap of length L costs  gap_open + gap_extend * L  (BLAST convention).
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from bioutil import read_fasta_nonempty, read_matrix, find_matrix  # noqa: E402

NEG = -10 ** 9
EPS = 1e-9


def pair_score(a, b, i, j, matrix, used, used_score):
    """Score of aligning a[i-1] with b[j-1] (1-based i, j).

    Pairs used by an earlier alignment get `used_score` (0 by default)."""
    if (i, j) in used:
        return used_score
    return matrix.get((a[i - 1], b[j - 1]), matrix.get(("X", "X"), -1))


def fill_tables(a, b, matrix, gap_open, gap_extend, used, used_score):
    """Fill the three Gotoh tables for a local alignment."""
    n, m = len(a), len(b)
    first = gap_open + gap_extend            # cost of a gap of length 1
    M = [[NEG] * (m + 1) for _ in range(n + 1)]
    X = [[NEG] * (m + 1) for _ in range(n + 1)]
    Y = [[NEG] * (m + 1) for _ in range(n + 1)]
    best, best_cell = 0, None
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            s = pair_score(a, b, i, j, matrix, used, used_score)
            # a local alignment may start fresh here (the 0), or extend one
            prev = max(0, M[i - 1][j - 1], X[i - 1][j - 1], Y[i - 1][j - 1])
            M[i][j] = prev + s
            # gap tables: open from a match cell, or extend an existing gap
            X[i][j] = max(M[i - 1][j] - first, X[i - 1][j] - gap_extend)
            Y[i][j] = max(M[i][j - 1] - first, Y[i][j - 1] - gap_extend)
            if M[i][j] > best:
                best, best_cell = M[i][j], (i, j)
    return M, X, Y, best, best_cell


def traceback(a, b, M, X, Y, cell, matrix, gap_open, gap_extend, used, used_score):
    """Walk back from the best M cell. Returns (row_a, row_b, pairs, start_i, start_j)."""
    first = gap_open + gap_extend
    i, j = cell
    state = "M"
    ra, rb, pairs = [], [], []
    while True:
        if state == "M":
            s = pair_score(a, b, i, j, matrix, used, used_score)
            ra.append(a[i - 1]); rb.append(b[j - 1]); pairs.append((i, j))
            target = M[i][j] - s              # score of whatever came before
            if abs(target) < EPS:             # alignment starts here
                break
            if abs(M[i - 1][j - 1] - target) < EPS:
                state = "M"
            elif abs(X[i - 1][j - 1] - target) < EPS:
                state = "X"
            else:
                state = "Y"
            i, j = i - 1, j - 1
        elif state == "X":                    # a[i] against a gap
            ra.append(a[i - 1]); rb.append("-")
            came_from_match = abs(M[i - 1][j] - first - X[i][j]) < EPS
            state = "M" if came_from_match else "X"
            i -= 1
        else:                                 # b[j] against a gap
            ra.append("-"); rb.append(b[j - 1])
            came_from_match = abs(M[i][j - 1] - first - Y[i][j]) < EPS
            state = "M" if came_from_match else "Y"
            j -= 1
    return "".join(reversed(ra)), "".join(reversed(rb)), pairs[::-1], i, j


def suboptimal_alignments(a, b, matrix, n=3, gap_open=11, gap_extend=1,
                          used_score=0, min_score=1):
    """Return up to n alignments as dicts, best first, with no shared letter pairs."""
    used, results = set(), []
    for _ in range(n):
        M, X, Y, best, cell = fill_tables(a, b, matrix, gap_open, gap_extend, used, used_score)
        if cell is None or best < min_score:
            break
        ra, rb, pairs, si, sj = traceback(a, b, M, X, Y, cell, matrix, gap_open,
                                          gap_extend, used, used_score)
        results.append(dict(score=best, row_a=ra, row_b=rb, pairs=pairs,
                            a_start=pairs[0][0], a_end=pairs[-1][0],
                            b_start=pairs[0][1], b_end=pairs[-1][1]))
        used.update(pairs)                    # forbid these pairs from now on
    return results


def rescore(aln, matrix, gap_open, gap_extend):
    """Recompute an alignment's score from its two rows (used by the tests)."""
    total, gap = 0, None
    for x, y in zip(aln["row_a"], aln["row_b"]):
        if x == "-" or y == "-":
            total -= gap_extend + (0 if gap == (x == "-") and gap is not None else gap_open)
            gap = (x == "-")
        else:
            total += matrix[(x, y)]
            gap = None
    return total


def format_alignment(aln, name_a="seq1", name_b="seq2", width=60):
    """Pairs-of-lines blocks:  seq1 line / match line / seq2 line."""
    ra, rb = aln["row_a"], aln["row_b"]
    pa, pb = aln["a_start"], aln["b_start"]
    lw = max(len(name_a), len(name_b))
    out = []
    for k in range(0, len(ra), width):
        x, y = ra[k:k + width], rb[k:k + width]
        mid = "".join("|" if p == q else (" " if "-" in (p, q) else ".") for p, q in zip(x, y))
        ea = pa + sum(c != "-" for c in x) - 1
        eb = pb + sum(c != "-" for c in y) - 1
        out.append("%-*s %5d %s %d" % (lw, name_a, pa, x, ea))
        out.append("%-*s       %s" % (lw, "", mid))
        out.append("%-*s %5d %s %d" % (lw, name_b, pb, y, eb))
        out.append("")
        pa, pb = ea + 1, eb + 1
    return "\n".join(out)


def looks_like_dna(*seqs):
    """True when at least 90% of all letters are A, C, G, T, U or N."""
    letters = "".join(seqs)
    return len(letters) > 0 and sum(c in "ACGTUN" for c in letters) >= 0.9 * len(letters)


def main(argv=None):
    ap = argparse.ArgumentParser(description="n non-intersecting suboptimal local alignments")
    ap.add_argument("--seq1", required=True, help="FASTA file (first record used)")
    ap.add_argument("--seq2", help="FASTA file; omit to align seq1 with itself (finds repeats)")
    ap.add_argument("--matrix", default=None,
                    help="matrix name or path (default: NUC.4.4 if the sequences look like DNA, else BLOSUM62)")
    ap.add_argument("-n", type=int, default=3, help="number of alignments")
    ap.add_argument("--gap-open", type=float, default=None, help="default 5 with a DNA matrix, 11 otherwise")
    ap.add_argument("--gap-extend", type=float, default=None, help="default 2 with a DNA matrix, 1 otherwise")
    ap.add_argument("--used-score", type=float, default=0,
                    help="score given to pairs used by earlier alignments (default 0, as assigned)")
    ap.add_argument("--min-score", type=float, default=1)
    ap.add_argument("--width", type=int, default=60)
    args = ap.parse_args(argv)

    name1, s1 = read_fasta_nonempty(args.seq1)[0]
    if args.seq2:
        name2, s2 = read_fasta_nonempty(args.seq2)[0]
    else:
        name2, s2 = name1 + "(self)", s1
    # Choose the scoring table: a DNA table for DNA, a protein table otherwise (unless the user chose one).
    dna_input = looks_like_dna(s1, s2)
    matrix_name = args.matrix or ("NUC.4.4" if dna_input else "BLOSUM62")
    dna_matrix = os.path.basename(matrix_name).upper().startswith("NUC")
    gap_open = args.gap_open if args.gap_open is not None else (5 if dna_matrix else 11)
    gap_extend = args.gap_extend if args.gap_extend is not None else (2 if dna_matrix else 1)
    if dna_input and not dna_matrix:
        print("warning: the sequences look like DNA but %s is a protein matrix; "
              "use --matrix NUC.4.4 for DNA" % matrix_name, file=sys.stderr)
    matrix = read_matrix(find_matrix(matrix_name))
    alns = suboptimal_alignments(s1, s2, matrix, args.n, gap_open, gap_extend,
                                 args.used_score, args.min_score)
    n1, n2 = (name1.split() or ["seq1"])[0][:12], (name2.split() or ["seq2"])[0][:12]
    print("%d alignment(s) of %s (%d) vs %s (%d), matrix %s, gaps %g+%g*L" %
          (len(alns), n1, len(s1), n2, len(s2), matrix_name, gap_open, gap_extend))
    for k, al in enumerate(alns, 1):
        ident = sum(p == q for p, q in zip(al["row_a"], al["row_b"]))
        print("\n=== Alignment %d: score %g, length %d, identity %d (%.0f%%), %s %d-%d, %s %d-%d ===" %
              (k, al["score"], len(al["row_a"]), ident, 100.0 * ident / len(al["row_a"]),
               n1, al["a_start"], al["a_end"], n2, al["b_start"], al["b_end"]))
        print(format_alignment(al, n1, n2, args.width))


if __name__ == "__main__":
    main()
