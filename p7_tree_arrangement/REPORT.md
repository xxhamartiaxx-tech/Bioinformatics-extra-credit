# P7: Tree arrangement

**Task.** Given a tree (from PP5 or PP6), rearrange it by rotating internal nodes so that the distance between adjacent terminal nodes is minimised. Use at least 50 taxa and BLOSUM62 to calculate distances. Report trees before and after rearrangement (draw the trees) and the sum of pairwise distances between neighbouring leaves. Do enough replicates (at least 20) to compare mean and standard deviation of the original and rearranged trees and show that the distance is significantly decreased. A genetic algorithm may be used (any approach is allowed). +25 pts: compare a greedy approach with a GA approach.

## 1. Introduction
Rotating the two subtrees at an internal node changes the picture of a tree, not the tree. A tree with n leaves can be drawn in 2^(n−1) leaf orders, 2^49 ≈ 5.6 × 10^14 for 50 taxa, so exhaustive search is impossible; but the best order puts similar sequences next to each other, which helps reading trees and displaying data (for example heat maps next to a tree).

## 2. Approach (`arrange.py`)
* **Trees and sequences:** 50-leaf trees from the PP5 simulator (aligned protein sequences of 200 residues) at 100 and 200 PAM.
* **Distance:** for two aligned sequences S(a,b) is the sum of BLOSUM62 scores over the columns, and d(a,b) = (S(a,a) + S(b,b))/2 − S(a,b); identical sequences have d = 0.
* **Objective:** the sum of d over neighbouring leaves in left-to-right order (49 terms).
* **Greedy:** bottom-up. At each node both children are already arranged; I try both child orders and both orientations of each child (a subtree is reversed by rotating all nodes inside it) and keep the junction with the smallest distance between the two touching end leaves.
* **Genetic algorithm:** a chromosome has one bit per internal node (49 bits; 1 = rotate). Population 60, 150 generations, tournament selection (size 3), uniform crossover (probability 0.8), mutation of on average 2 bits per chromosome, the two best kept (elitism).
* **Exact optimum (my addition):** dynamic programming over (subtree, first leaf, last leaf) (Bar-Joseph et al. 2001). It gives the best possible value, so that greedy and GA can be judged against the truth and not only against each other. It was checked against brute force over all 256 rotations of 15 random 9-leaf trees.
* **Drawing:** phylograms (x = mutations from the root) and heat maps of the distance matrix in leaf order, before and after (`draw.py`). The program asserts that the drawn tree has the leaf order whose sum is reported.

## 3. Results
**Example tree** (50 taxa, 100 PAM, seed 3; `results/example_50taxa.png`, Newick files `*_before.nwk`, `*_after.nwk`): sum of neighbouring distances 12076.5 originally, 11890.0 greedy (−1.5%), 11778.0 GA (−2.5%), 11749.5 optimum (−2.7%). After rotation, the heat map shows the similar sequences in tighter blocks along the diagonal.

**30 replicate trees per condition** (mean ± sd over trees, `results/experiment_30trees.txt`, per-tree data in `results/per_tree.csv`):

| 100 PAM | sum of distances | reduction vs original | above optimum |
|---|---|---|---|
| original order | 14105 ± 1454 | – | 3.34% |
| random rotations (mean of 100) | 14099 ± 1453 | 0.04% | 3.30% |
| greedy | 13786 ± 1422 | 2.26% | 1.00% |
| GA | 13677 ± 1416 | 3.04% | 0.20% |
| exact optimum | 13650 ± 1413 | 3.23% | 0 |

| 200 PAM | sum of distances | reduction vs original | above optimum |
|---|---|---|---|
| original order | 22324 ± 1521 | – | 3.05% |
| random rotations (mean of 100) | 22286 ± 1521 | 0.17% | 2.87% |
| greedy | 21838 ± 1528 | 2.19% | 0.79% |
| GA | 21704 ± 1524 | 2.79% | 0.17% |
| exact optimum | 21668 ± 1520 | 2.95% | 0 |

**Significance.** The distance is lower after rearrangement in 30 of 30 trees for every method and both distances. Paired t-tests, original vs rearranged, 100 PAM: greedy p = 2e-18, GA p = 5e-22, optimum p = 7e-23; 200 PAM: p = 2e-17, 2e-20, 3e-21 (Wilcoxon p between 1.9e-9 and 1.7e-6 because only 30 pairs are available). GA beats greedy in all 30 trees at both distances (paired t-test p = 1e-14 and 6e-13).

**GA settings** (`results/ga_mutation_rate.txt`, `results/ga_tuning.txt`, 10 trees): with population 100 and 300 generations the gap to the optimum was 0.30%, 0.19%, 0.11%, 0.21% and 0.75% for 0.25, 1, 2, 4 and 8 expected bit flips per chromosome, so 2 was used. With 2 flips, effort 30 × 50 / 60 × 150 / 100 × 300 / 200 × 600 gives gaps of 0.49%, 0.15%, 0.11%, 0.06% and costs 0.04, 0.22, 0.73, 3.1 s per tree; the exact optimum was reached in 0, 2, 3 and 4 of 10 trees (3 of 30 at the default setting). Greedy takes under a millisecond and the exact DP 0.01–0.02 s per tree.

## 4. Discussion and conclusion
Rearrangement reduces the neighbouring-leaf distance sum highly significantly, but by only about 3%: the order is already constrained by the tree, so sister leaves are adjacent in every arrangement and rotations only change which clades meet at the junctions. The original order of a simulated tree is arbitrary (random rotations give the same sum as the original, 0.04–0.17% lower), so the 3% is the real gain available. Greedy gets about 70-75% of the possible gain at essentially no cost; the GA gets about 94% of it (0.2% above the optimum) in about 0.2 s, and is always better than greedy here, but more GA effort improves slowly. Since the exact DP is faster than the GA and optimal for this objective, the GA is only needed if the objective changes (for example, if it includes other terms that break the DP). Limitations: distances come from aligned sequences without gaps; the BLOSUM-based distance is not a true metric, which does not matter for the algorithms; results are for 50 taxa and 200-residue sequences.
