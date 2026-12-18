# PP3: Sequence randomization preserving k-mer content

**Task.** Randomize a sequence preserving its k-mer word content (1-letter, 2-letter, 3-letter, ...). This can be done by sampling with or without replacement, but then the k-mer content will not match exactly; a more complicated approach gives an exact solution with Euler's method. Input and output in FASTA, any alphanumeric alphabet; k selectable from 1 to 6 or more; additional output shows the original and randomized k-mer content. Bonus: implement both a sampling solution and an exact Euler solution.

## 1. Introduction
Randomized sequences are the background against which alignment scores, motifs and models are judged. A randomization that keeps the composition (k = 1) or the dinucleotide / tripeptide content (k = 2, 3) removes the sequence order but keeps the local statistics, so it is a fair null model.

## 2. Approach (`randomize.py`)
* **Sampling with replacement** (`sample_sequence(..., replacement=True)`): after each (k-1)-letter context the next letter is drawn with the probability observed in the original (a Markov chain of order k-1). Counts match only on average.
* **Sampling without replacement** (`replacement=False`): the same, but each k-mer that is used is subtracted from the table, like drawing from an urn. If no unused k-mer fits the current context the letter is drawn from the overall composition, so exactness is still not guaranteed.
* **Exact (Euler)** (`euler_randomize`): nodes are the (k-1)-mers and each k-mer occurrence is an edge. The original sequence is an Eulerian path (it uses each edge once) from its first to its last (k-1)-mer. Another Eulerian path between the same two nodes is a different sequence with exactly the same k-mer counts. A random one is built as in Altschul & Erickson: every node except the end picks a "last exit" edge, the last exits must form a tree pointing to the end node (drawn with Wilson's loop-erased random walk), the other out-edges are shuffled before the last exit, and the sequence is read off by walking from the start. The first and last k-1 letters are therefore kept.
* The program prints a table of original and randomized counts and the sum of absolute count differences (0 = exact).

## 3. Results
**Correctness** (`results/run_tests.txt`, 13 checks pass). The Euler method gave identical k-mer counts in every run for DNA (k = 1–7), protein (k = 1–4) and an alphanumeric toy sequence (k = 1–3), kept both ends, and never returned the original 1 kb sequence at k = 3 (0/50). On a toy sequence (ABAABBABAB, k = 2) all 16 valid sequences were enumerated by brute force; 20,000 Euler draws gave chi-square 7.3 with 15 degrees of freedom (99.9% limit 37.8), so the draws are uniform over the possible answers.

**Accuracy of the three methods** (`results/accuracy_vs_k.txt`; error = sum over all words of |original − new|, 50 runs, mean ± sd):

| k | DNA with repl. | DNA without repl. | DNA Euler | protein with repl. | protein without repl. | protein Euler |
|---|---|---|---|---|---|---|
| 1 | 41.8 ± 17.1 | 0 | 0 | 60.4 ± 11.6 | 0 | 0 |
| 2 | 97.5 ± 17.8 | 4.1 ± 2.0 | 0 | 183.0 ± 11.9 | 10.2 ± 4.8 | 0 |
| 3 | 197.1 ± 24.3 | 9.6 ± 4.4 | 0 | 229.3 ± 20.7 | 39.7 ± 16.7 | 0 |
| 4 | 389.8 ± 24.1 | 23.5 ± 10.6 | 0 | 242.2 ± 71.9 | 131.1 ± 52.2 | 0 |
| 5 | 602.2 ± 25.1 | 43.9 ± 15.6 | 0 | 346.1 ± 119.4 | 334.2 ± 145.0 | 0 |
| 6 | 735.8 ± 44.5 | 87.0 ± 29.3 | 0 | 337.2 ± 175.7 | 274.7 ± 174.2 | 0 |

(DNA: 1063 nt; protein: 320 aa. Exact results out of 50: Euler 50/50 everywhere; without replacement 50/50 at k = 1 for both sequences and 1/50 for DNA at k = 2, otherwise 0/50; with replacement never.)

**Exact does not mean different** (`results/euler_diversity.txt`). For DNA the Euler output keeps about 25% of positions identical to the original at every k (the chance level for four bases), so it is a thorough shuffle. For the protein the identity is 5.8–8.4% for k = 1–3, 47% (± 20) at k = 4 and exactly 100% for k = 5 and 6: all 50 runs returned the original sequence.

## 4. Discussion and conclusion
Sampling with replacement is cheap but its error grows with k, because the number of possible words (4^k, 20^k) soon exceeds the sequence length and the sampled counts spread out. Without replacement the error is roughly ten times smaller for DNA, and is exact at k = 1 where it is simply a shuffle, but it fails for the protein at k ≥ 4, where almost every word occurs once, the urn runs dry for the current context and the method falls back on composition. The Euler method is exact for all k and alphabets and keeps the end words fixed. Its limit is information, not code: when nearly every k-mer is unique the only Eulerian path is the original, so no randomization is possible while preserving all counts (protein k ≥ 5 here). For protein nulls, k = 1–3 are useful; for DNA, k up to 6 still shuffles freely at this length. The program meets all requirements and the bonus (both a sampling and an exact solution).
