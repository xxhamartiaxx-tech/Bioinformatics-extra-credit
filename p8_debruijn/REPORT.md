# P8 – De Bruijn graph assembly and the Lander–Waterman equation

**Task.** Simulate a random genome (optionally with repeats) and reads; build the De Bruijn graph from k-mers; trace contigs, breaking at
ambiguous connections; report fragments and connections (bonus: plot). Test on varying lengths with enough replicates to compare the
number of contigs with Lander–Waterman, and answer: *does error rate affect the accuracy of the Lander–Waterman prediction?*

## 1. Introduction
A De Bruijn graph assembler cuts reads into k-mers, makes every k-mer an edge between its two (k−1)-mers, and reports the unambiguous paths as contigs. The Lander–Waterman equation predicts how many contigs a perfect, repeat-free sequencing project leaves, because with random read positions some parts of the genome are covered by no read. This report builds the simulator and assembler, checks the assembler against that prediction on many replicate genomes, and asks how sequencing errors (and repeats) change the agreement.

## 2. Method

Reads are 100 bp, k = 25 unless stated. A contig ends where the graph has a branch or a dead end. With perfect reads and no repeats the
only way a contig can end is a gap in coverage. Lander–Waterman predicts the number of such gaps as **N·exp(−c(1−θ))**, N reads,
c = coverage, θ = T/L, where T is the overlap needed to join two reads.

**Which T?** A De Bruijn graph joins two reads when they share k−1 bases (they then share a (k−1)-mer node), so I used T = k−1 = 24, θ = 0.24.
(An earlier draft used T = k; it was wrong. `check_assumptions.py` locates every read in the genome with `str.find`, counts the "islands" of reads
joined by an overlap of at least T bases without using the assembler, and compares with the assembler's contig count: with T = k−1 they agree in 300 of 300
trials on small genomes (1.5–9 kb) and in 100 of 100 on 20–40 kb genomes; with T = k only in 236 of 300 and 20 of 100, because T = k splits two reads that overlap
by exactly k−1 bases while the graph joins them. Output: `results/check_assumptions.txt`.)

**Edge correction.** The exponential formula assumes an infinite genome. A finite genome always has at least one contig, so I also report
`lw_refined = 1 + (N−1)(1−g/M)^N` with g = L−(k−1), M = G−L+1 possible start positions. It treats start positions as continuous, so it is an approximation; a direct simulation of the island count
(same file) shows it is 1–4% too high (it ignores that several reads can start at the same position).

All experiments: 30 replicates per cell (mean ± sd shown), seeds fixed; raw output in `results/lander_waterman_30reps.txt`.

## 3. Tests of the program (14 checks pass, `results/run_tests.txt`)
Includes: letter frequency and read-count checks; error-free reads are exact substrings and the observed error rate is 0.0203 for a requested 0.02; full coverage of a repeat-free genome gives one contig equal to the genome; a planted repeat (flank A, repeat R, B, R, C) gives exactly 4 contigs and 4 connections, and the repeat contig has the expected length; known-answer Lander–Waterman and island counts; contig count equals island count (T = k−1) in 40 random trials; one sequencing error adds contigs and `min_count=2` removes them again.

## 4. Results

**Experiment 1 – no errors, no repeats (G = 2 kb–50 kb, coverage 0.5–10).** Observed/LW ratio is 0.94–1.04 for coverage ≤ 4 at every genome size
(e.g. G = 10 kb, c = 2: predicted 43.7, observed 43.0 ± 2.9; G = 50 kb, c = 1: 233.8 vs 231.5 ± 7.5). The contig count is highest near
c = 1–2 and falls with coverage, as the equation says. At c ≥ 6 the simple formula underestimates (G = 10 kb, c = 10: 0.5 predicted, 1.5 observed),
because a genome cannot have fewer than one contig; the refined formula fixes this (1.4 vs 1.5 observed; obs/refined 0.88–1.08 in all 35 cells,
the extremes being a few-contig cell and 50 kb, c = 10). Observed values also equal the true island count in every cell, so the remaining differences come from
sampling noise and from the small bias of the formula (1–4% high), not from assembler error.

**Experiment 2 – substitution errors (G = 10 kb).** The prediction does not contain the error rate, and it fails once errors appear:

| coverage | error 0 | 0.1% | 0.5% | 1% | 2% | LW prediction |
|---|---|---|---|---|---|---|
| 2 | 43.2 | 83 | 215 | 342 | 460 | 43.7 |
| 5 | 11.0 | 133 | 556 | 956 | 1444 | 11.2 |
| 10 | 1.6 | 251 | 1093 | 1934 | 3015 | 0.5 |

Each error creates up to k novel k-mers that form a short branch (a "bubble"/spur) and cut the true contig, so contigs rise roughly with
(number of errors); at c = 5 even 0.1% error multiplies the count by 12. Dropping k-mers seen once (`min_count = 2`) removes most of these:
c = 10: 5.8 contigs at 0.1% error and 41 at 1% (vs 251 and 1934 raw). The filter has a price: at c = 2 with *no* errors it raises the count from 43 to 66,
because true k-mers covered once are discarded. At 2% error and c = 10 the filter is overwhelmed (127 contigs). So the filter helps at high coverage and hurts at low coverage.

**Experiment 3 – repeats (G = 10 kb, c = 10, 200-bp repeat).** Contigs: 1.4 (no repeat), 4.2 (2 copies), 6.5 (3), 10.9 (5), while the island count stays ≈ 1.2–1.4.
A repeat longer than the reads makes the graph branch at both ends of each copy, so contigs break there even at full coverage; Lander–Waterman cannot predict this either.
Example (`results/example_contig_graph.png`, 3 kb genome, 150-bp repeat ×2): the repeat becomes its own 150-bp contig that connects to its flanks, the hub of the picture.

## 5. Discussion and answers

* **Contigs vs Lander–Waterman.** With perfect reads and a unique genome the agreement is within a few percent over the useful range (coverage 0.5–4). The equation counts coverage gaps only; use the T = k−1 overlap and, for few expected contigs, the finite-genome form.
* **Does error rate affect the accuracy of the prediction? Yes, strongly.** The prediction is independent of the error rate, but the observed count is not: even 0.1% error gives a 2× (c = 2) to 12× (c = 5) to 500× (c = 10) discrepancy. The higher the coverage the worse it gets, since the equation predicts about one contig while errors still cut the graph at every mistake. Error filtering restores most of the agreement at high coverage, not at low coverage.
* Repeats are a second effect of the same kind: breaks not caused by coverage gaps.
* Limits: substitution errors only (no indels), uniform read starts, one read length and k (k = 25, read 100); the reverse strand is not simulated.

## 6. Conclusion
The assembler reproduces the Lander–Waterman prediction to within a few percent for error-free reads of a repeat-free genome, once the overlap is taken as k−1 and the finite genome is accounted for. The prediction is not robust to sequencing errors: at 0.1% error the observed contig number is 2 to 500 times larger than predicted, depending on coverage, and filtering rare k-mers repairs this only at high coverage. Repeats longer than the reads add further contigs. For real projects the equation therefore gives only a lower bound for the contig number.
