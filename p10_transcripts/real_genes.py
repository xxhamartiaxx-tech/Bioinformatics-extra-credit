#!/usr/bin/env python3
"""P10 test on REAL genes: Augustus gene models of the supplied assembly.

No BLAST/NCBI here, so the reference is the annotated protein (an Augustus prediction, i.e. a good but
not experimentally proven answer).  For each selected gene we cut the genomic DNA (coding strand, 40 nt of
flank each side), run longest_orf with
    (A) the assignment's motifs  intron = AG...GT     (B) the biological motifs  intron = GT...AG
and compare the ORF protein with the annotated one:
    covered   = longest block shared by both proteins / annotated length
    exact     = ORF protein == annotated protein
    extra     = residues of the ORF outside the shared block (extra end regions)
Usage: python3 real_genes.py [n_genes] [max_genomic_len]       (defaults 40, 1500)
"""
import difflib, os, sys, statistics as st
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "common"))
import genes as G
from transcripts import longest_orf

N = int(sys.argv[1]) if len(sys.argv) > 1 else 40
MAXLEN = int(sys.argv[2]) if len(sys.argv) > 2 else 1500


def pick_genes():
    """Multi-exon genes, 1-3 introns, all introns 30-250 nt, short enough to run fast.  Deterministic order."""
    out = []
    for gid, g in sorted(G.load_genes().items()):
        if not 2 <= len(g["cds"]) <= 4:
            continue
        rec = G.gene_record(g, flank=40)
        ex = rec["exons"]
        introns = [ex[i + 1][0] - ex[i][1] - 1 for i in range(len(ex) - 1)]
        if min(introns) < 30 or max(introns) > 250 or len(rec["dna"]) > MAXLEN:
            continue
        if rec["protein"].endswith("*") or "*" in rec["protein"][:-1]:
            continue
        out.append((gid, rec, introns))
    return out


def compare(orf_protein, ref):
    """Compare an ORF protein with the annotated protein.
    Shared blocks of >= 5 identical residues count as 'correct'; every other ORF residue is 'extra':
    before the first block (N-terminal end), after the last block (C-terminal end) or between blocks (internal)."""
    ref = ref.rstrip("*")
    sm = difflib.SequenceMatcher(None, orf_protein, ref, autojunk=False)
    m = sm.find_longest_match(0, len(orf_protein), 0, len(ref))
    # all shared blocks of >= 5 residues (shorter ones are chance matches); everything else in the ORF is "extra"
    blocks = [b for b in sm.get_matching_blocks() if b.size >= 5]
    matched = sum(b.size for b in blocks)
    n_end = c_end = 0
    internal = []
    if blocks:
        n_end = blocks[0].a                                   # ORF residues before the first shared block
        c_end = len(orf_protein) - (blocks[-1].a + blocks[-1].size)
        internal = [blocks[i + 1].a - (blocks[i].a + blocks[i].size) for i in range(len(blocks) - 1)]
        internal = [x for x in internal if x > 0]
    else:
        n_end = len(orf_protein)
    return dict(exact=orf_protein == ref, covered=m.size / len(ref), extra=len(orf_protein) - m.size,
                correct_frac=matched / len(orf_protein), recovered=matched / len(ref),
                n_end=n_end, c_end=c_end, internal=internal)


def main():
    genes = pick_genes()
    step = max(1, len(genes) // N)
    chosen = genes[::step][:N]
    print("%d candidate genes (2-4 exons, introns 30-250 nt, <= %d nt); testing %d\n" % (len(genes), MAXLEN, len(chosen)))
    summary = {}
    for label, donor, acc, max_in in (("A: AG...GT (assignment)", "AG", "GT", 250), ("B: GT...AG (biological)", "GT", "AG", 250),
                                      ("C: no splicing (plain longest ORF)", "GT", "AG", 0)):
        rows = []
        for gid, rec, introns in chosen:
            r = longest_orf(rec["dna"], donor, acc, 30, max_in)
            if r is None:
                rows.append((gid, None))
                continue
            c = compare(r["protein"], rec["protein"])
            real = {(rec["exons"][i][1], rec["exons"][i + 1][0] - 2) for i in range(len(rec["exons"]) - 1)}   # 0-based, inclusive
            c.update(real_found=len(real & set(r["introns"])), len_orf=len(r["protein"]), len_ref=len(rec["protein"].rstrip("*")), n_introns=len(r["introns"]),
                     true_introns=len(introns))
            rows.append((gid, c))
        summary[label] = rows
        ok = [c for _, c in rows if c]
        print(label)
        print("  genes with an ORF:           %d/%d" % (len(ok), len(rows)))
        print("  exact annotated protein:     %d/%d" % (sum(c["exact"] for c in ok), len(rows)))
        print("  >=95%% of annotated protein:  %d/%d" % (sum(c["covered"] >= .95 for c in ok), len(rows)))
        print("  mean fraction covered:       %.3f" % st.mean(c["covered"] for c in ok))
        print("  ORF longer than annotated:   %d/%d  (median extra residues %.0f)" % (
            sum(c["len_orf"] > c["len_ref"] for c in ok), len(rows), st.median(c["extra"] for c in ok)))
        print("  fraction of the ORF that is correct (residues in shared blocks >= 5 aa): mean %.3f, median %.3f" % (
            st.mean(c["correct_frac"] for c in ok), st.median(c["correct_frac"] for c in ok)))
        print("  fraction of the annotated protein recovered (same blocks):               mean %.3f" % st.mean(c["recovered"] for c in ok))
        ne = [c["n_end"] for c in ok if c["n_end"] > 0]
        ce = [c["c_end"] for c in ok if c["c_end"] > 0]
        ie = [x for c in ok for x in c["internal"]]
        print("  extra regions at the N-terminal end: %d genes, mean length %.0f aa" % (len(ne), st.mean(ne) if ne else 0))
        print("  extra regions at the C-terminal end: %d genes, mean length %.0f aa" % (len(ce), st.mean(ce) if ce else 0))
        print("  extra internal regions (retained/misplaced intron or other-frame sequence): %d regions in %d genes, mean length %.0f aa" % (
            len(ie), sum(1 for c in ok if c["internal"]), st.mean(ie) if ie else 0))
        print("  real introns recovered:      %d of %d" % (sum(c["real_found"] for c in ok), sum(c["true_introns"] for c in ok)))
        print("  ORF uses 0 introns:          %d/%d (annotated genes all have >=1)" % (sum(c["n_introns"] == 0 for c in ok), len(rows)))
        print()
    print("per gene (A | B): ORF aa / annotated aa, covered, introns used vs true")
    for (gid, a), (_, b) in zip(summary["A: AG...GT (assignment)"], summary["B: GT...AG (biological)"]):
        f = lambda c: "none" if not c else "%4d/%-4d cov %.2f int %d/%d %s" % (
            c["len_orf"], c["len_ref"], c["covered"], c["n_introns"], c["true_introns"], "EXACT" if c["exact"] else "")
        print("%-14s A: %-38s B: %s" % (gid, f(a), f(b)))


if __name__ == "__main__":
    main()
