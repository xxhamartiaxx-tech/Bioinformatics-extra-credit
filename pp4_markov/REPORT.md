# PP4: Sequence evolution – Markov models of DNA and protein

**Task.** Using real sequences, build order 0–3 (protein) and 0–4 (DNA) Markov models from sequences that are not highly similar (< 50% identity for DNA, < 30% for protein); generate sequences from them; test with a chi-square test whether generated and real k-mer word frequencies come from the same distribution. If chi-square cannot reject this the model is called sufficient to generate protein-like or DNA-like sequences. Scoring: 10 pts selection of training sequences (document the sequences and their similarity, justify the number and independence); 15 pts Markov models of order 0–3 / 0–4; 15 pts statistical tests comparing real and generated data (consider how many replicates are needed). 40 pts each for DNA and protein.

## 1. Introduction
An order-N Markov model gives P(letter | previous N letters). It is widely believed that an order-0 (independent) model is adequate for protein while DNA needs a higher order. I test that with held-out real data rather than assuming it.

## 2. Approach
**Training data** (`select_training.py`, `redundancy.py`). BLAST is not installed here, so I wrote a documented filter: words (DNA 8-mers, protein 3-mers) of the kept sequences are indexed; a candidate votes for the diagonals it shares with kept sequences; the best diagonals are extended without gaps and the highest fraction of identical letters in a sliding window (DNA 100 nt, protein 60 aa) is the similarity. A candidate is rejected if the similarity to any kept sequence is ≥ 0.50 (DNA, both strands) or ≥ 0.30 (protein). The score is a *local ungapped* identity, so it can miss very distant gapped homologs; this is stated as a limitation.
* **DNA:** random, non-overlapping 2000-nt windows of the supplied assembly (no N). 563 candidates examined, 500 kept, 63 rejected (rejected: median similarity 0.51, max 0.96). Kept windows: median similarity to any earlier kept window 0.45, 95th percentile 0.48, maximum 0.49. Split at random: training 300 windows (600,000 nt), held-out set A 100 (200,000 nt), held-out set B 100.
* **Protein:** proteins translated from the Augustus gene models (100–1500 aa). 890 examined, 800 kept, 90 rejected (median 0.40, max 0.98). Kept: median 0.217, 95th percentile 0.267, maximum 0.290. Training 500 proteins (230,872 aa), held-out A 150 (70,621 aa), B 150 (69,862 aa).
* Why these numbers: the order-4 DNA model has 4^5 = 1,024 probabilities and the order-3 protein model 20^4 = 160,000, so 600 kb and 231 k residues are large enough for DNA but, as shown below, not for protein order 3. Every set (train, A, B) is mutually non-redundant, so held-out data are independent of the training data. The per-sequence similarities are in `results/*_selection.tsv`.

**Models** (`markov.py`). Counts are kept for every context length 0..N; probabilities use a pseudocount of 0.5; an unseen context backs off to a shorter one; generation samples letter by letter (the first N letters use the shorter contexts).

**Test** (`evaluate.py`). In one replicate, n real sequences are drawn from held-out set A and an equal number of synthetic sequences with the same lengths are generated from the model (trained on the training set only). Non-overlapping words of length w are counted in both (overlapping words share letters and are not independent) and a chi-square test of homogeneity is done, pooling words with fewer than 10 occurrences. I repeat this for 200 replicates and report the fraction rejected at α = 0.05; the standard error of that fraction is 0.015, which is why 200 replicates were used. As a control, a sample from a second real held-out set B is compared with A in the same way.

## 3. Results
**Control: real data do not behave like a simple multinomial.** Real-vs-real is rejected far more than 5% (`results/chi2_*.txt`): protein w = 1 83%, DNA w = 1 89%, w = 3 98%. Sequences differ in composition (gene to gene), and I suspect (not tested here) that the 3-periodicity of coding DNA adds to this for DNA, since counting words at fixed offsets would expose it most at w = 3. The real-vs-real rate is an upper bound for a good model, because it carries sampling noise from two real samples, while model-vs-real carries it from one.

**Protein** (200 replicates, 40 proteins ≈ 19,500 aa per sample). Rejection rate:

| compared with real A | w=1 | w=2 | w=3 |
|---|---|---|---|
| real B (control) | 0.83 | 0.40 | 0.17 |
| order 0 | 0.52 | 0.75 | 0.20 |
| order 1 | 0.65 | 0.26 | 0.12 |
| order 2 | 0.61 | 0.28 | 0.10 |
| order 3 | 1.00 | 0.99 | 0.18 |

Order 0 passes for composition (w = 1) but fails for dipeptides (0.75, above the control 0.40); orders 1 and 2 are below the control at w = 2 and 3. Order 3 is rejected everywhere (median χ²/df 10.9 at w = 1). Held-out bits per letter (`results/bits_per_letter.txt`): order 0: 4.170, order 1: 4.164, order 2: 4.179, order 3: 4.379 (training value 3.80). So order 3 (7,946 of 8,000 contexts seen) memorises the training proteins and is worse than order 0 on new proteins, and order 2 is already slightly worse. Sample-size scan (`results/power_scan_protein.txt`): at w = 2 the order-0 rejection rate rises 0.34 → 0.48 → 0.81 → 0.97 → 1.00 for 10, 20, 40, 80 and 150 proteins, while orders 1 and 2 stay at 0.23–0.43.

**DNA** (200 replicates, 30 windows = 60,000 nt per sample):

| compared with real A | w=1 | w=2 | w=3 | w=4 |
|---|---|---|---|---|
| real B (control) | 0.89 | 0.83 | 0.98 | 0.41 |
| order 0 | 0.39 | 1.00 | 1.00 | 1.00 |
| order 1 | 0.37 | 0.32 | 0.99 | 0.98 |
| order 2 | 0.46 | 0.32 | 0.63 | 0.52 |
| order 3 | 0.45 | 0.36 | 0.69 | 0.14 |
| order 4 | 0.43 | 0.35 | 0.67 | 0.11 |

At w = 4 only orders 3 and 4 are indistinguishable from real data (0.14 and 0.11, against a control of 0.41); orders 0–2 are rejected (1.00, 0.98, 0.52). In the sample-size scan (`results/power_scan_dna.txt`), order 0 is rejected at w = 4 in 94% of replicates already with 12 windows, order 2 needs 100 windows to reach 1.00, whereas orders 3 and 4 stay between 0.10 and 0.18 for every size up to 100 windows (200 kb). The gain in held-out likelihood is small: 1.9986 bits (order 0) to 1.9892 bits (order 4) per base, because most of the assembly is close to random at the word level.

## 4. Discussion and conclusion
* **Protein:** an independent (order-0) model reproduces amino-acid composition but is rejected for dipeptides once about 40 proteins are compared, so the common belief holds only for small data sets or composition-level questions. Order 1 (and 2) generate protein-like words and are the best choice, with order 1 the best on held-out likelihood; order 3 is overfitted with this training set (230 k residues for 160,000 parameters).
* **DNA:** a "DNA-like" model needs order 3 or higher for 4-letter words; order 4 gives the lowest held-out bits and passes the w = 4 test. This agrees with the statement that DNA needs a higher-order model.
* **Caveat that matters for interpreting the p-values:** no model passes every row. For w = 1–3 on DNA even the best models are rejected 35–70% of the time, but so is real-vs-real (83–98%), because real windows are heterogeneous (differences in composition between windows, and probably codon periodicity) while a single Markov chain is homogeneous. The correct reading is therefore relative to the control, not to 5%.
* **Replicates:** 200 replicates give a rejection rate with s.e. 0.015, enough to separate 0.05 from 0.15 but not 0.05 from 0.07. Results depend strongly on the sample size (power scan), so a single big comparison would reject every imperfect model; I report both the multi-size scan and the held-out likelihood.
* Limits: redundancy filtering is by local ungapped identity (not BLAST); only one random split was used; the strongest conclusions (order 3–4 for DNA, order 1 for protein, order 3 protein overfits) are supported by two independent criteria (chi-square and held-out likelihood).
