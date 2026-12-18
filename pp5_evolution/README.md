# PP5 – Simulated protein evolution with a known tree (Python 3)

Install: Python 3.8+, `numpy` (`pip install numpy`). The PAM250 file is in `../data/matrices`.

Run:

    python3 evolve.py --leaves 20 --time 100 --length 200 --seed 11 --out results/example_20leaves_100pam
    python3 evolve.py --leaves 20 --time 100 --dist gamma --shape 3          # bonus: gamma-distributed events
    python3 evolve.py --leaves 15 --time 200 --root my_protein.fa            # use your own root protein

Parameters: `--leaves` (number of leaf sequences), `--time` (total evolution time in PAM units = % true mutations per site),
`--length` (random root protein, at least 100), `--root` (FASTA), `--extinction` (extinction/speciation rate ratio, default 0.3),
`--dist geometric|gamma|normal`, `--shape`, `--seed`, `--out`.
Outputs `PREFIX.fasta` (alignment), `PREFIX.nwk` (true tree), `PREFIX.tsv` (true mutations above the diagonal, observed differences below).

Tests: `python3 run_tests.py` (16 checks). Experiments: `python3 experiments.py`. PAM model check: `python3 pam_model.py`.
Files: `evolve.py` (simulator) · `pam_model.py` (PAM1 matrix) · `tree.py` (tree class, Newick, distances; also used by PP6 and P7).
