# P10 – Potential transcripts: longest spliced ORF

**Task.** For a DNA sequence, find the spliced sequence with the longest ORF on the forward strand, where an intron *begins with AG and ends with GT* (inclusive); a codon may span a splice junction; the ORF must have no stop codon; output the protein. Test on real DNA containing introns. Testing: choose real DNA sequences containing introns, compare the ORF with the real gene (BLAST or MSA), report what fraction of the predicted ORF is correct and the number and length of extra regions at the ends (UTR-like) and internally (retained introns); at least 10 genes.

## 1. Introduction
Eukaryotic genes are interrupted by introns, so the protein cannot be read from genomic DNA by looking for an open reading frame alone: the introns must be removed first, and removing one can change the reading frame downstream. The assignment asks for the spliced sequence that contains the longest open reading frame, where an intron is any segment that begins with a donor motif and ends with an acceptor motif. The questions are whether the program is correct, and, on real genes, what fraction of the predicted ORF is correct and how many extra residues (at the ends and internally) it contains.

## 2. Method
Dynamic programming over (position, partial codon) from right to left: at each base either read it as coding sequence or jump over a candidate intron that starts there. `best[pos][buffer]` = most sense codons that can still be read before an in-frame stop. The answer is the ATG with the largest `1 + best`. A traceback gives exons and introns.
This is exact for the model (checked against brute force) and costs O(L × 21 × introns per position), instead of enumerating the 2^k splicings.
Assumptions I had to make, stated openly: introns must be 30–250 nt (otherwise every AG..GT pair counts, and the candidate number grows with L²; 250 covers most introns of the supplied genome); the ATG start codon is contiguous in the genomic DNA; an ORF must end in a stop codon. The donor/acceptor are parameters, since real introns are **GT…AG** (all 21,170 introns of the 8,526 multi-exon genes in the supplied annotation are GT…AG; note that Augustus only predicts canonical splice sites, so this confirms the convention rather than testing it), the opposite of the assignment text. I ran both.

## 3. Tests (7 pass, `results/run_tests.txt`)
* 300 random short sequences: the DP's longest ORF equals brute-force enumeration of every possible splicing.
* Constructed genes (exon1 + intron + exon2) where the only long ORF needs the splice: recovered exactly (36 aa) for AG…GT and for GT…AG; a codon split by the junction is read correctly (protein M A9 K8); no ATG, no stop, `--allow-open` cases.
* Two test-design lessons: a random intron body can contain more motifs, so the program legitimately finds a different, longer splicing than the one planted; I therefore use plain/stop-rich intron bodies in the planted tests. An intron without stops in the unspliced frame also lets the unspliced read run on, so the planted ORF has to be long enough to win.

## 4. Results on real genes (`results/real_genes.txt`)
Reference: the Augustus protein of 40 genes (evenly spaced from the 3,428 genes with 2–4 exons, all introns 30–250 nt, genomic region ≤ 1500 nt, 40 nt of flank on each side, coding strand). BLAST is not available here, so I compared each ORF protein with the annotated protein using the shared blocks of at least five identical residues (a global alignment would give similar numbers). The annotation is a prediction, not experimental proof. "Correct" is the share of ORF residues inside shared blocks; every other ORF residue is "extra": before the first block (N-terminal end), after the last (C-terminal end), or between two blocks (internal, i.e. a retained piece of intron or sequence from another frame).

| | A: AG…GT (assignment) | B: GT…AG (biological) | C: no splicing |
|---|---|---|---|
| ORF protein identical to the annotation | 0/40 | 4/40 | 0/40 |
| fraction of the ORF that is correct (mean / median) | 0.80 / 0.84 | 0.87 / 0.91 | 0.83 / 0.92 |
| fraction of the annotated protein recovered (mean) | 0.85 | 0.94 | 0.52 |
| ORF longer than the annotated protein | 31/40 | 36/40 | 3/40 |
| extra region at the N-terminal end | 6 genes, mean 16 aa | 4 genes, mean 9 aa | 7 genes, mean 28 aa |
| extra region at the C-terminal end | 10 genes, mean 34 aa | 10 genes, mean 30 aa | 19 genes, mean 27 aa |
| extra internal regions | 54 regions in 33 genes, mean 30 aa | 49 regions in 32 genes, mean 25 aa | 5 regions in 5 genes, mean 27 aa |
| real introns chosen exactly | 0/75 | 13/75 | – |

## 5. Discussion
* **The program is correct for the model it implements.** It agrees with brute-force enumeration on 300 random sequences and reproduces the planted spliced proteins exactly. The remaining differences from the annotation are differences in the model, not bugs.
* **Most of each ORF is right, but it is rarely the right protein.** With the biological motifs 87% of the ORF residues are inside blocks shared with the annotated protein and 94% of the annotated protein is recovered, yet only 4 of 40 ORFs are identical and 36 of 40 are longer than the annotated protein. The extra residues are mostly internal (about 49 regions of about 25 aa in 32 genes): introns are almost free in this model, since nearly any motif pair 30–250 nt apart is a legal intron, so the longest ORF is found by skipping or keeping stretches of intron and other frames until the frame stays open. Only 13 of the 75 real introns were chosen exactly.
* **The assignment's AG…GT motifs are not the real ones.** All 21,170 introns of the supplied annotation are GT…AG (Augustus predicts only canonical sites, so this reflects the predictor's convention as well as biology), so with AG…GT no real intron is found (0/75). It still gives long ORFs that are mostly made of real exon sequence (80% correct, 85% of the protein recovered), but with more extra sequence at both ends (6 and 10 genes) and inside.
* **Without splicing** the ORF is mostly correct (83%) but only about half of the protein is recovered (0.52) because the ORF stops at the first intron.
* A single longest-ORF criterion therefore over-extends genes. A real gene finder adds start and stop contexts, intron length and strength scores, codon usage, or homology to a known protein.

## 6. Conclusion
The program finds the exact longest spliced ORF under the stated rules (introns of 30–250 nt, contiguous ATG) and handles codons that span splice junctions. On 40 real genes, with the biological GT…AG motifs, about 87% of each predicted ORF is correct and 94% of the annotated protein is recovered, but the ORF is usually longer than the real protein (about 25 aa of extra sequence inside and 10–30 aa at the ends), and with the assignment's AG…GT motifs the introns found are never the real ones. Limits: forward strand only, split start codons are not considered, introns outside 30–250 nt cannot be found, one genome and 40 genes, and the reference is an annotation.
