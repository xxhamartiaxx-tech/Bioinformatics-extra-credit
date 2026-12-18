"""Shared helpers: FASTA I/O, NCBI-format scoring matrices, genetic code.

Written from scratch (no Biopython dependency) so every project runs with
only numpy / scipy / matplotlib installed.
"""
import itertools
import math
import os
import sys

BASES = "ACGT"
AMINO = "ACDEFGHIKLMNPQRSTVWY"

# Standard genetic code, codon order TCAG
_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {a + b + c: _AA[i] for i, (a, b, c) in
               enumerate(itertools.product(_B, repeat=3))}
STOPS = {"TAA", "TAG", "TGA"}


def read_fasta(path_or_handle):
    """Return list of (name, sequence). Sequence is upper-case, no whitespace."""
    close = False
    if isinstance(path_or_handle, str):
        # utf-8-sig: Windows editors sometimes put an invisible byte-order mark at the start of the file
        fh = open(path_or_handle, encoding="utf-8-sig", errors="replace")
        close = True
    else:
        fh = path_or_handle
    records, name, parts = [], None, []
    for line in fh:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(parts).upper()))
            name, parts = line[1:].strip() or "unnamed", []      # a bare ">" line still gets a name
        elif line.startswith(";"):
            continue
        else:
            parts.append("".join(line.split()))      # drop blanks inside a line, e.g. "ACGTACGTAC GTACG"
    if name is not None:
        records.append((name, "".join(parts).upper()))
    if close:
        fh.close()
    return records


def read_fasta_nonempty(path):
    """read_fasta for files given on the command line: stop with a clear message
    when the file is empty or has no '>' name line, instead of failing later with an IndexError."""
    records = read_fasta(path)
    if not records or not any(seq for _, seq in records):
        sys.exit("error: no FASTA sequence found in %s (each sequence must start with a '>' name line)" % path)
    return records


def write_fasta(records, path_or_handle=None, width=60):
    """Write (name, sequence) pairs as FASTA, wrapped at `width` letters.
    `path_or_handle` can be a file name, an open file, or None for the screen."""
    out = sys.stdout if path_or_handle is None else path_or_handle
    close = False
    if isinstance(out, str):
        out = open(out, "w")
        close = True
    for name, seq in records:
        out.write(">%s\n" % name)
        for i in range(0, len(seq), width):
            out.write(seq[i:i + width] + "\n")
    if close:
        out.close()


def read_matrix(path):
    """Read an NCBI-format scoring matrix. Returns dict[(a,b)] -> int score."""
    cols, mat = None, {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.split()
            if cols is None:
                cols = f
                continue
            row = f[0]
            for c, v in zip(cols, f[1:]):
                mat[(row, c)] = float(v) if "." in v else int(v)
    return mat


def matrix_dir():
    here = os.path.dirname(os.path.abspath(__file__))
    return os.path.join(here, "..", "data", "matrices")


def find_matrix(name_or_path):
    """Accept a path or a bare name such as BLOSUM62 living in data/matrices."""
    if os.path.exists(name_or_path):
        return name_or_path
    p = os.path.join(matrix_dir(), name_or_path)
    if os.path.exists(p):
        return p
    raise FileNotFoundError("scoring matrix not found: %s" % name_or_path)


def translate(dna, frame=0):
    out = []
    for i in range(frame, len(dna) - 2, 3):
        out.append(CODON_TABLE.get(dna[i:i + 3], "X"))
    return "".join(out)


def revcomp(s):
    return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def kmer_counts(seq, k):
    d = {}
    for i in range(len(seq) - k + 1):
        w = seq[i:i + k]
        d[w] = d.get(w, 0) + 1
    return d


def wrap(s, w=60):
    return [s[i:i + w] for i in range(0, len(s), w)]
