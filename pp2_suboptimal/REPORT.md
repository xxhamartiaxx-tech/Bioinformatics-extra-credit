# PP2: Suboptimal alignments

**Task.** For DNA or protein sequences, report *n* non-intersecting suboptimal alignments: no pair of letters used in an earlier alignment may be used again, which is done by recalculating the score matrix with the score of every letter pair of earlier alignments set to zero. Requirements: choose a DNA or protein scoring table read from a file; use a local algorithm with affine gap penalties; show alignments in pairs-of-lines blocks.

## 1. Introduction
The best local alignment shows only the strongest similarity. Repeats, domains that occur twice and weaker homologous regions appear as the second, third, ... best alignments, provided those do not simply re-use the first one. Zeroing the used letter pairs is the Waterman–Eggert idea: a pair that scores 0 can never help a local alignment, so the earlier result cannot reappear.

## 2. Approach (`suboptimal.py`)
1. `fill_tables` builds three Gotoh tables (`M` letters aligned, `X` gap in sequence 2, `Y` gap in sequence 1) with a floor of 0 (local). A gap of length L costs open + extend·L. Scores come from a matrix file read by `read_matrix`.
2. `traceback` follows the best cell back to the start and records every aligned pair (i, j).
3. `suboptimal_alignments` stores those pairs in a set `used`; `pair_score` returns 0 for any pair in the set. The tables are refilled and the next best alignment is found. This repeats n times or until no score reaches `min_score`.
4. `format_alignment` prints blocks of sequence 1, a match line (`|` identical, `.` different) and sequence 2 with coordinates.

## 3. Results
Test data (`make_test_data.py`, seeded): a protein with two diverged copies (about 75% identity to a common ancestor) of a 60-residue domain at 41–100 and 151–210; a mutated third copy as the query; and an analogous DNA case with an 80-nt unit at 61–140 and 211–290.

* **Protein domain vs repeat protein** (BLOSUM62, 11+1·L): alignment 1 = 41–100 vs query 1–60, score 199, 72% identity; alignment 2 = 151–210, score 164, 63%; alignment 3 = score 20, 24 residues, 25% identity (`results/protein_domain_hits.txt`).
* **Protein against itself:** alignment 1 is the trivial full diagonal (250/250 identities, score 1424); alignments 2 and 3 are the repeat found as two mirror images (41–100 vs 151–210 and the reverse, score 177 each); alignment 4 scores 43 (`results/protein_self_alignment.txt`).
* **DNA** (NUC.4.4, 5+2·L): alignments 1 and 2 recover both unit copies (61–140 and 211–290, score 355, 94% identity); alignment 3 scores 95 over 99 columns with many gaps (`results/dna_unit_hits.txt`).
* **Is alignment 3 real?** 200 random protein pairs of the same sizes give a best score of 28.4 ± 5.0, a second of 24.8 ± 3.3 and a third of 22.8 ± 2.7 (`results/null_scores.txt`), so 20 is background. For DNA (100 random 350-nt vs 80-nt pairs, `results/null_scores_dna.txt`) the third alignment scores 81.7 ± 6.7, so the observed 95 is also background (about 2 SD above the mean), while the two real copies (355) are far above the null maximum of 128.
* **Correctness checks** (`run_tests.py`, all pass): reported scores equal the score recomputed from the printed rows; no letter pair is shared by two alignments; scores never increase; and on 25 random cases every alignment's score equals an independently written affine Smith–Waterman run on the same masked matrix.

## 4. Discussion and conclusion
The method finds the planted copies in order of strength and the later alignments fall to background level, which is the signal to stop. A self-alignment always begins with the trivial diagonal; the repeat then appears twice, once above and once below the diagonal, so the useful number of distinct alignments is about half of what is printed. Because only used *pairs* are forbidden, a later alignment may run next to an earlier one and re-use neighbouring letters with other partners; alignment 3 of the DNA case is of this kind, a gapped, low-identity re-alignment of the same region, and the null distribution shows when to ignore it. The program satisfies every requirement: matrix from file (DNA or protein), local alignment with affine gaps, non-intersecting alignments by zeroing used pairs, and pairs-of-lines output.
