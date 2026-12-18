# PP5: Evolution / Trees – simulating sequences on a known tree

**Task.** Generate a series of sequences related by a simulated evolutionary process. Starting with a protein sequence (at least 100 residues), apply a random mutation process based on the PAM model. At random times duplicate the sequence creating speciation events; at random times remove some species (extinctions). This is the known tree: the exact relationships and the branch lengths (number of mutations between sequences) are known. Input parameters: total evolution time (% true mutations) and number of leaf sequences. Speciation and extinction follow a constant probability per step (bonus: a distribution such as normal or gamma). Report the final sequences as a multiple alignment, the tree in Newick format, and the n × n table of the true number of mutations between pairs and the observed number of differences.

## 1. Introduction
A simulation with a known answer is the only way to measure how well tree-building methods work (PP6 and P7). It must generate realistic substitutions, a tree with speciation and extinction, and a record of every mutation.

## 2. Approach
* **PAM model** (`pam_model.py`). Only the PAM250 *scores* are in the data files, so I recovered probabilities: q(a,b) = p(a)p(b)·exp(λ·S(a,b)) with λ = ln2/3 (the scale given in the file) and Dayhoff amino-acid frequencies p; M250 is q normalised by rows. One PAM step is a fractional power of M250 (eigen-decomposition of the symmetric form), chosen so that exactly 1% of residues change per step; a few tiny negative entries (down to −0.002) caused by the rounded integer scores are set to zero. Check: repeated application of this PAM1 matrix gives identity 99.0% at 1 PAM, 50.7% at 80 PAM, 44.1% at 100 PAM and 20.2% at 250 PAM, in line with the classical PAM table (about 50% at 80 and 20% at 250).
* **Tree skeleton** (`grow_tree`). Time runs in steps of 1 PAM. A lineage waits for a random time and then speciates (two daughters) or goes extinct; the speciation rate is ln(N)/(T(1−e)) so that N leaves are expected after T steps, with extinction rate e times that (default e = 0.3). The run is repeated until exactly N leaves are alive at time T. Constant probability per step means geometrically distributed waiting times; the bonus models draw the waiting times from a gamma or a normal distribution with the same mean.
* **Pruning** (`prune`). Extinct lineages are deleted and nodes with a single child are merged, leaving the true tree of the survivors.
* **Sequences** (`mutate`, `evolve_sequences`). The root protein (random with Dayhoff composition, or from a FASTA file) is copied down the tree. For a branch lasting d steps each site jumps from mutation to mutation: the waiting time for residue a is geometric with the PAM1 change probability of a, and the new residue is drawn from the PAM1 row. Every substitution is counted, so the branch length is the true number of mutations. There are no indels, so the leaf sequences are already an alignment.
* **Outputs.** Alignment (FASTA), true tree (Newick, branch length = mutations), and an n × n table with true mutations (path length in the tree) above the diagonal and observed differences below it.

## 3. Results
**Correctness** (`results/run_tests.txt`, 16 checks pass): exactly N leaves, equal sequence lengths, Newick round trip, branch lengths sum to the counted mutations, observed differences never exceed true mutations, all leaves equidistant in time. The simulation agrees with the PAM matrix: at 100 PAM the mean identity between the ancestor and the leaves is 0.441 (30 runs × 8 leaves), the value predicted by 100 applications of PAM1 (0.441), and the mean number of mutations per site on a root-to-leaf path is 1.001.

**Example** (`results/example_20leaves_100pam.*`): 20 leaves, 200 residues, 100 PAM, seed 11, 33 skeleton tries, true tree length 945 mutations. Its Newick tree is
`((S01:9,S02:11):175,((((S03:34,S04:32):26,((S05:6,S06:10):27,(S07:5,S08:5):24):7):4,...` (full string in `results/example_20leaves_100pam.nwk`); the 20 × 20 true / observed table is in the `.tsv` and `.txt` files.

**True vs observed distances** (30 families of 20 leaves, 300 residues; `results/experiments.txt`):

| time (PAM) | tree length (mutations) | mean true pair distance | mean observed differences | observed / true |
|---|---|---|---|---|
| 50 | 845 ± 125 | 177.5 ± 27.4 | 115.9 ± 11.1 | 0.65 |
| 100 | 1646 ± 309 | 338.6 ± 57.0 | 167.0 ± 14.2 | 0.49 |
| 200 | 3181 ± 559 | 656.7 ± 114.5 | 212.6 ± 11.3 | 0.32 |

**Waiting-time distribution** (100 PAM): tree length is 1646 ± 309 for constant probability, 1606 ± 356 for gamma shape 1 (the same distribution, in continuous form), 1695 ± 168 for shape 3, 1800 ± 128 for shape 10 and 1750 ± 156 for a normal distribution with cv 1/3. Regular waiting times (large shape) make trees less variable and make the target number of leaves easier to hit (22–25 tries instead of 56 on average).

## 4. Discussion and conclusion
Observed differences saturate: the longer the evolution, the more true mutations are hidden by multiple substitutions at the same site, back-mutations and conservative changes. The mean observed distance grows only from 116 to 213 while the true distance quadruples, which is why distance methods must correct for multiple hits (PP6). More regular event times produce longer, less variable trees because there are fewer very long unbranched lineages. The simulator provides the three required outputs and the bonus waiting-time distributions. Limitations: no insertions or deletions; one rate for all sites (the PAM model has no among-site rate variation); and the PAM1 matrix is reconstructed from rounded PAM250 scores, which gives a PAM250 identity of 20.2% rather than exactly 20%.
