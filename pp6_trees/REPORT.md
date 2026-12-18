# PP6: Parsimony and UPGMA trees

**Task.** 6.1 Implement the parsimony algorithm as described in class. For 50 random trees with 20 leaves (from PP5) compute the true tree length (known from the simulation) and the estimated length (parsimony); give mean and standard deviation of the difference; repeat for 50%, 100% and 200% evolution; are the differences significant? 6.2 Do the same for UPGMA trees built from the observed mutational distances: implement UPGMA (bonus: Fitch-Margoliash branch lengths), compare the distances estimated from the tree with the true distances of the simulation, report mean and sd of the RMS difference, repeat for 50/100/200%, and test for significant differences.

## 1. Introduction
The PP5 simulator gives, for every alignment, the true tree and the true number of mutations. Parsimony counts the minimum number of mutations, so it cannot see hidden (multiple, back) mutations; UPGMA works on observed differences and should therefore suffer the same saturation unless it is corrected.

## 2. Approach
* **Fitch parsimony** (`parsimony.py`). Pass 1 (leaves to root): the state set of a node is the intersection of its children's sets if not empty, otherwise the union and the length increases by 1. Pass 2 (root to leaves): a node takes the parent's residue if it is in its own set, otherwise the first residue of its set (rule 4 of the lecture). The 20 residues are bits of an integer, so all 300 sites are processed at once. The length is evaluated on the true topology.
* **UPGMA** (`upgma.py`): closest pair joined at height d/2, new distances are size-weighted averages (the equal-weight variant reproduces the lecture's primate example: 104.5 and 165.5). I ran UPGMA on (a) the raw observed numbers of differences and (b) distances corrected with the Kimura protein formula K = −ln(1 − p − 0.2p²) from the lecture (p capped at 0.85).
* **Fitch–Margoliash bonus.** For the UPGMA topology the branch lengths are re-estimated by least squares, minimising Q = Σ(D_ij − d_ij)² between the input distances and the tree path lengths (the criterion given in the lecture for Fitch–Margoliash; solved directly with numpy `lstsq`, negative lengths set to 0, optional 1/D² weights in the code). This is the criterion, not the step-by-step FM procedure of the lecture.
* **Comparison.** For each of 50 simulated families (20 leaves, 300 residues, seeds fixed) at 50, 100 and 200 PAM: tree length (sum of branch lengths) vs the true tree length; RMS over the 190 leaf pairs between the true mutation counts and the tree distances; normalised Robinson–Foulds distance between the UPGMA and true topologies. Significance: paired t-tests; Kruskal–Wallis and ANOVA across times.

## 3. Results (`results/experiment_50trees.txt`, `results/per_tree.csv`)
**6.1 Parsimony** (mean ± sd over 50 trees):

| PAM | true length | Fitch length | true − Fitch | relative error | t-test p |
|---|---|---|---|---|---|
| 50 | 825 ± 128 | 722 ± 102 | 104 ± 31 | 12% | 3e-28 |
| 100 | 1569 ± 334 | 1204 ± 209 | 365 ± 133 | 23% | 1e-24 |
| 200 | 3200 ± 572 | 1933 ± 263 | 1267 ± 348 | 39% | 4e-30 |

Parsimony underestimates the length in every one of the 150 trees. The relative error grows with time (ANOVA p = 4e-70; Kruskal–Wallis p = 1e-28). Ancestral residues reconstructed in pass 2 agree with the true ancestors in 97.2%, 92.5% and 81.8% of internal-node sites. The parsimony length of the UPGMA topology (724, 1205, 1934) is almost the same as that of the true topology.

**6.2 UPGMA** (mean ± sd):

| PAM | method | tree length | true − estimated | RMS distance difference |
|---|---|---|---|---|
| 50 | raw | 616 ± 78 | 210 ± 55 | 65.8 ± 20.3 |
| 50 | Kimura-corrected | 815 ± 127 | 10 ± 17 | 10.5 ± 3.4 |
| 50 | corrected + least squares | 818 ± 128 | 7 ± 20 | 10.0 ± 3.4 |
| 100 | raw | 944 ± 140 | 625 ± 202 | 178.3 ± 59.5 |
| 100 | Kimura-corrected | 1540 ± 339 | 29 ± 38 | 20.2 ± 7.3 |
| 100 | corrected + least squares | 1550 ± 341 | 20 ± 37 | 22.9 ± 8.4 |
| 200 | raw | 1381 ± 163 | 1818 ± 440 | 494.5 ± 131.9 |
| 200 | Kimura-corrected | 3449 ± 754 | −249 ± 281 | 158.1 ± 116.1 |
| 200 | corrected + least squares | 3523 ± 749 | −324 ± 277 | 188.8 ± 115.8 |

(true tree lengths as above; "raw + least squares" differs from "raw" by less than 2 mutations.) Raw UPGMA tree lengths differ significantly from the truth at all times (p < 1e-26). Corrected trees also differ significantly (paired t-test p = 7e-5, 2e-6, 9e-8 at 50, 100, 200 PAM) but only by 1–3% at 50–100 PAM; at 200 PAM they are 8% too long. The RMS error depends strongly on the time (Kruskal–Wallis p = 1.5e-28 raw, 7e-26 corrected), and correction lowers it significantly at every time (Wilcoxon p = 1.8e-15). The normalised Robinson–Foulds distance between the UPGMA and true topologies is 0.07 ± 0.06 for raw and corrected distances at all three times.

## 4. Discussion and conclusion
**Yes, the estimated and known trees differ significantly, and the difference is a systematic bias, not noise.** Both parsimony and uncorrected UPGMA underestimate because they only see the visible differences; the saturation seen in PP5 (observed/true = 0.65, 0.49, 0.32) translates directly into shorter trees, and the error grows with the evolutionary distance. Correcting the distances removes most of the bias up to 100 PAM; at 200 PAM the observed differences (p ≈ 0.7) are in the range where the Kimura formula is steep and noisy, so it overshoots (−249 ± 281) and the RMS error remains large. Topology is recovered well (normalised Robinson-Foulds distance 0.07) even from raw distances because the simulated tree is clock-like, the situation for which UPGMA is designed; rate variation between lineages would hurt it. The least-squares (Fitch–Margoliash) branch lengths fitted the input distances better but did not give better estimates of the true distances, because the limiting error is in the input distances, not in the branch-length method. All requirements are met including the bonus; limitations are the fixed 300-residue length, a single rate for all sites, and that parsimony was evaluated on the true topology rather than a searched one.
