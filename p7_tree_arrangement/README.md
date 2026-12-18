# P7 – Tree arrangement by rotating internal nodes (Python 3)

Install: Python 3.8+, `numpy`, `scipy`, `matplotlib`. Needs `../pp5_evolution` (tree simulator) and `../common` (BLOSUM62 file).

Run:

    python3 arrange.py --leaves 50 --time 100 --seed 3 --out results/example_50taxa    # simulate a tree, rearrange, draw
    python3 arrange.py --tree my.nwk --fasta my_alignment.fa --out results/mine          # your own tree and aligned sequences
    python3 experiment.py 30        # 30 trees x 2 evolutionary distances, all methods (about 30 s)
    python3 run_tests.py            # 10 tests, including a brute-force check of every method on small trees

`arrange.py` prints the sum of distances between neighbouring leaves for the original order, greedy, GA and the exact optimum, and with
`--out` writes `*_before.nwk`, `*_after.nwk` and a figure with both trees and the distance heat maps.
Files: `arrange.py` (distances, greedy, GA, exact DP) · `draw.py` (figures) · `experiment.py` · `results/` (all outputs, `per_tree.csv`).
