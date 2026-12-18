# PP1: Alignment of a DNA sequence with a protein sequence

**Task (from the assignment).** Align a DNA sequence and a protein sequence based on the translated sequences of the DNA; only forward reading frames are needed. Use a local alignment algorithm (bonus: global too); FASTA input; a scoring table such as BLOSUM or PAM read from a file; affine gaps within reading frames; length-independent gaps between reading frames (bonus: affine gaps between frames); show results in pairs-of-lines blocks with both the DNA and the translated protein.

## 1. Introduction
A gene's protein is often known before its genomic DNA is annotated. Aligning the protein to the DNA directly, instead of translating one frame first, lets the alignment follow the protein across frameshifts and introns. This program does that with a dynamic program over (nucleotide position, protein position).

## 2. Approach and implementation (`dna_protein_align.py`)
* **Codon grid.** Position *i* is the last nucleotide of a codon, so a codon's frame is fixed by *i* mod 3. Moving from (i-3, j-1) to (i, j) aligns one codon with one residue in the same frame.
* **Three Gotoh states per cell**: `M` (codon aligned to residue, scored from the matrix with the codon translated by the standard genetic code), `X` (codon against a gap) and `Y` (residue against a gap). Gap of length L costs open + extend·L, so within-frame gaps are affine.
* **Frame jumps.** From a codon ending at i' in a different frame to a codon ending at i, skipping i−3−i' nucleotides, the cost is `frame_open + frame_extend × skipped`. With the default `frame_extend = 0` the cost is independent of the length skipped (this covers 1-nt frameshifts and introns alike). `frame_extend > 0` gives the affine bonus. A running maximum per frame class and protein column makes this O(1) per cell, so the whole algorithm is O(n·m), the same as ordinary alignment.
* **Local** mode floors scores at 0 and takes the best `M` cell. **Global** mode forces both sequences to be used end to end (up to two leading and trailing nucleotides are free because they cannot form a codon).
* The traceback recomputes the predecessor of each cell instead of storing pointers. Output shows the DNA codons, the frame (1–3), the translation, a match line (`|` identical, `:` positive) and the protein; `[Nnt]` marks a frame jump that skips N nucleotides.

## 3. Results
**Synthetic tests with known answers** (`run_tests.py`, all 9 pass; `results/run_tests.txt`). A 120-residue random protein was back-translated and embedded between 90-nt flanks.

| Test | Result |
|---|---|
| plain gene | 120/120 identities at DNA 91–450, score 710 |
| +1 nt between codons | one jump, segments 91–270 and 272–451, 120/120 identities, score 698 = 710 − 12 |
| +1 nt inside a codon | 119/120; that residue cannot be aligned (score 690) |
| 44-nt intron | one jump skipping 44 nt, 120/120, score 698 |
| affine frame penalty 0.25/nt | score 687 = 710 − 12 − 0.25·44 |
| mutant protein (12 substitutions, −3 aa, +3 aa) | 3 codon gaps, 3 residue gaps, 117 aligned columns |
| global, no flanks | same score as local (710); with an intron, all residues aligned, 1 jump |

On 60 random small cases with frame jumps disabled, the scores equal an independent textbook Smith–Waterman over each frame.

**Real data.** I took Augustus-predicted genes from the supplied assembly with 2–4 exons, 60 nt of flank each side, and aligned each translated protein back to its own genomic DNA (`real_gene_test.py`, 40 genes, `results/real_gene_test.txt`). Mean protein identity was 99.9%, and 109 of 111 true exons (98.2%) were recovered with both boundaries within ±6 nt. Typical introns here are about 50 nt.

**Sensitivity to the frame penalty** (`results/frame_open_sensitivity.txt`):

| frame_open | genes with spurious extra segments | exons recovered |
|---|---|---|
| 8 | 23/40 | 98.2% |
| 12 | 22/40 | 98.2% |
| 16 | 15/40 | 85.6% |
| 20 | 5/40 | 65.8% |
| 30 | 0/40 | 52.3% |

## 4. Discussion
The model recovers frameshifts and exon structure exactly when the signal is clean. Three behaviours follow from the scoring rules and are worth knowing:
1. **Splice-site ambiguity.** Exon edges can slide by a few nucleotides when neighbouring bases happen to give equal scores (e.g. an intron found at 267–311 instead of 271–314). The alignment is optimal; the true boundary needs splice signals, which are not part of this model.
2. **Same-frame introns.** An intron whose length is a multiple of 3 stays in the same frame, so by the specification it is an affine codon gap (cost 11 + L/3 ≈ 26–28 for 45–50 nt). Two flat frame jumps (2 × 12 = 24) are cheaper, so the program inserts a tiny spurious "exon" of one codon. This explains the extra segments in about half the real genes.
3. **Trade-off.** Raising `frame_open` removes those spurious segments but also makes real frame-changing introns too expensive, so short exons are dropped (recovery falls to 52% at 30). The default of 12 keeps nearly all true exons at the price of some extra islands, which are easy to spot (1–3 codons).

A 1-nt insertion inside a codon costs one residue because the damaged codon exists in no frame. Global mode with flanking DNA forces the flanks to align too, so for global use the DNA should be the coding region.

**Conclusion.** The program meets all requirements and both bonuses (global + local; affine frame gaps via `--frame-extend`). The frame-jump penalty is the one parameter that matters in practice.
