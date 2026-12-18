# P9 – Regular-expression motifs from an alignment

**Task.** From a multiple alignment and user-defined sets of equivalent letters, find a (shortest) regular expression that matches the alignment's
sequences but not scrambled versions of them; train on a fraction (`fold`) of the sequences, test on the rest with equal numbers of per-sequence scrambles;
use cross validation; report precision, recall, F1; study the effect of training-set size and of the classes [ILMV],[DENQ],[HKR],[ST],[AG],[FWY],C,P.

## 1. Introduction
Short motifs in protein families can be written as regular expressions, in which a bracket stands for a set of similar amino acids. Given an alignment and a list of such equivalence classes, the aim is a regular expression that is as short as possible but still separates the real sequences from scrambled ones, and that works on sequences it was not trained on. This report describes a genetic-algorithm learner, tests it with held-out data and cross validation, and asks how the size of the training set and the use of equivalence classes change precision, recall and regex length.

## 2. Data
There is no real multiple alignment supplied, and no aligner for it here, so I built an *ungapped* one from real proteins: the Augustus predictions
(`../data`) contain 559 distinct 16-residue windows around a Walker-A (P-loop) ATP-binding motif `G....GK[ST]` (3 residues before, 5 after; one window per protein, duplicates removed).
All windows have equal length, so they are aligned column by column. **Caveat:** the windows were chosen with the Walker-A pattern, so the "right answer" is known
(that makes the learner checkable), but it also means this is an easy case with a strong motif; weaker motifs would give lower scores.

## 3. Method
Scrambling shuffles each sequence (composition kept). The regex is a run of consecutive columns; each token is a set of equivalence-class units (a unit is a class or a single letter, so `ILMV` appears in a regex only as a whole).
Search = genetic algorithm (population 60, 60 generations, tournament selection, elitism, column-wise crossover, mutations that widen/narrow/wildcard a token or grow/shrink the window).
Fitness = training F1 − 0.002 × length, so length only breaks ties. Matching is `re.search`, so the motif can be anywhere in the sequence. Training negatives are one scramble of each training sequence; test negatives are fresh scrambles.
A bug found while testing: the final pruning loop never ended when a wildcard column was "turned into a wildcard" again; fixed.

## 4. Tests (16 pass, `results/run_tests.txt`)
Units, regex text, scrambling, a hand-computed precision/recall/F1 (2/3, 1/2, 4/7), split sizes, and a toy alignment with a planted motif that the learner recovers (held-out F1 0.98, regex `C[DENQ]...P`, length 6; `[DENQ]` is the class that contains the planted D/E).
Also: tokens are always whole classes; no wildcard at the ends; pure random sequences give no motif (regex `.`, F1 0.67 = chance level for a regex that matches everything); 5-fold CV on the toy data has F1 0.993.

## 5. Results (`results/experiment_20reps.txt`, 20 random splits per cell, mean ± sd)

**Cross validation, 5-fold, whole data set.** With classes: P 0.964, R 1.000, F1 0.981 (regex `[AG]....[AG][HKR][ST]` in 4 folds, a 3-position `[AG][HKR][ST]` in one: F1 0.94). Without classes: P 0.996, R 1.000, F1 0.998 (`G....GK[ST]` in all folds).

**Effect of the training-set size (testing on the remainder):**

| train n (fraction) | F1, with classes | F1, no classes | length with classes | length no classes |
|---|---|---|---|---|
| 6 (1 %) | 0.795 ± 0.125 | 0.749 ± 0.238 | 3.4 | 2.6 |
| 11 (2 %) | 0.879 ± 0.076 | 0.872 ± 0.125 | 4.2 | 3.3 |
| 28 (5 %) | 0.950 ± 0.033 | 0.881 ± 0.091 | 6.2 | 4.5 |
| 56 (10 %) | 0.974 ± 0.023 | 0.963 ± 0.030 | 6.8 | 6.3 |
| 112 (20 %) | 0.986 ± 0.014 | 0.981 ± 0.024 | 7.4 | 6.8 |
| 224 (40 %) | 0.986 ± 0.015 | 0.991 ± 0.014 | 7.2 | 7.7 |
| 447 (80 %) | 0.985 ± 0.017 | 0.992 ± 0.012 | 6.8 | 7.1 |

* **Training size.** Very small training sets give short, unspecific regexes (2–4 positions such as `[HKR][ST]`) that match many scrambles: precision ≈ 0.8–0.9 and recall that varies a lot from split to split (sd up to 0.33).
  Precision, recall and F1 rise quickly up to about 10–20 % (50–110 sequences), then flatten; the regex becomes longer (about 7–8 positions) and stable (the same regex in 14–16 of 20 runs at 40–80 %).
  More data therefore mostly buys stability and the extra specific columns, not more recall: recall is already ≥0.99 at 10 % with classes.
* **Equivalence classes – better or not?** Not in this data set. With enough training data (≥ 40 %) single letters give higher precision (0.986–0.987 vs 0.970–0.973) and F1 (0.991–0.992 vs 0.985–0.986), and about the same length (7.1–7.7 vs 6.8–7.2 positions).
  Reason: the classes force the choice `[AG]`, `[HKR]` where the real motif has exactly `G` and `K`; those wider tokens also let scrambled sequences through. The classes only help when training data are scarce and the real
  motif contains whole classes (5 % training: F1 0.950 vs 0.881, and recall 0.960 vs 0.835), because a class lets the learner generalize from a few examples to the unseen member letters — the price is a lower precision. In the toy alignment, whose motif does consist of classes (`[DE]`, `[ILMV]`), the class-based regex was equally exact.
  With classes the minimum required training size for F1 ≥ 0.95 was ≈ 28 sequences, without ≈ 56 sequences (this is the part of the answer that depends on the data set).
* Replicates: the sd is large for ≤ 5 % training and small (≈ 0.015) from 20 % on, so a single split at small sizes is not trustworthy.

## 6. Limitations
One real test family (Walker A, ungapped; gaps in other alignments are treated as one more letter, which is covered by a unit test but not by a real data set), fixed-position regexes (no `.{n,m}` or alternation), one GA setting, and the windows were selected by the motif itself. The class set is a user parameter; the table says how *these* classes behave on *this* motif, not in general.

## 7. Conclusion
On 559 real Walker-A windows the learner rediscovers the planted motif and generalizes well: five-fold cross-validated F1 is 0.98 with the equivalence classes and 0.998 with single letters, and recall is 1.0 in both. About 10–20% of the sequences (50–110 sequences) are enough for an F1 near 0.97–0.98; smaller training sets give shorter, less specific regexes and unstable results. The classes helped only when training data were scarce; with enough data they made the regex less specific because a class cannot express a single letter such as G or K. This holds for this one motif, not for motifs in general.
