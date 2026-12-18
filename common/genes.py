"""Helpers for the supplied Augustus annotation of the SPAdes assembly.

GTF seqid 'f12spadesK' is the K-th record of f12spades.gt1000.aug.fa
(verified: all 13,198 start codons are ATG under this mapping).
"""
import os
from bioutil import read_fasta, revcomp, translate

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "real_assembly")
FASTA = os.path.join(DATA, "f12spades.gt1000.aug.fa")
GTF = os.path.join(DATA, "augustus.gtf")

_genome = None


def genome():
    """dict seqid -> sequence ('f12spades1', ...)."""
    global _genome
    if _genome is None:
        _genome = {"f12spades%d" % (i + 1): s for i, (_, s) in enumerate(read_fasta(FASTA))}
    return _genome


def load_genes(gtf=GTF):
    """Return dict gene_id -> {seqid, strand, exons:[(start,end)] sorted by genomic
    coordinate, transcript:t1 id}. Only transcripts ending in .t1 are used."""
    genes = {}
    with open(gtf) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            tid = f[8].split('transcript_id "')[1].split('"')[0]
            if not tid.endswith(".t1"):
                continue
            g = genes.setdefault(tid, dict(id=tid, seqid=f[0], strand=f[6], cds=[]))
            g["cds"].append((int(f[3]), int(f[4]), int(f[7])))
    for g in genes.values():
        g["cds"].sort()
    return genes


def gene_record(g, flank=0):
    """Extract a gene in transcript orientation.

    Returns dict(dna=genomic region (5'->3' on the coding strand) incl. flanks,
    exons=[(start,end)] 1-based inclusive in that region, cds=spliced CDS,
    protein=translation)."""
    seq = genome()[g["seqid"]]
    lo = max(1, g["cds"][0][0] - flank)
    hi = min(len(seq), g["cds"][-1][1] + flank)
    region = seq[lo - 1:hi]
    if g["strand"] == "+":
        exons = [(a - lo + 1, b - lo + 1) for a, b, _ in g["cds"]]
        cds = "".join(region[a - 1:b] for a, b in exons)
        dna = region
    else:
        L = len(region)
        dna = revcomp(region)
        exons = sorted((L - (b - lo + 1) + 1, L - (a - lo + 1) + 1) for a, b, _ in g["cds"])
        cds = "".join(dna[a - 1:b] for a, b in exons)
    prot = translate(cds)
    if prot.endswith("*"):
        prot = prot[:-1]
    return dict(id=g["id"], strand=g["strand"], dna=dna, exons=exons, cds=cds, protein=prot,
                genomic=(g["seqid"], lo, hi))
