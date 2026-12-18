# PP6 – Parsimony and UPGMA trees compared with the true tree (Python 3)

Install: Python 3.8+, `numpy`, `scipy`. Needs `../pp5_evolution` (simulator) and `../common`.

Run:

    python3 experiment.py 50 20          # 50 trees x 20 leaves at 50, 100 and 200 PAM (about 5 s); saved in results/
    python3 run_tests.py                 # 15 known-answer tests

Use the modules on your own data:

    from parsimony import fitch_length, assign_ancestors    # tree (tree.py Node) + {leaf name: sequence}
    from upgma import upgma, kimura_protein, least_squares_lengths, robinson_foulds, rms_difference

Files: `parsimony.py` (Fitch, both passes) · `upgma.py` (UPGMA, Kimura correction, least-squares branch lengths = Fitch-Margoliash
criterion, Robinson-Foulds, RMS) · `experiment.py` · `results/experiment_50trees.txt` and `results/per_tree.csv` (every tree).
