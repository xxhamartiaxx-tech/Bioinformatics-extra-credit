# PP3 – k-mer preserving sequence randomization (Python 3)

Install: Python 3.8+ only.

Run (FASTA in, FASTA out; the k-mer comparison table goes to the screen / stderr):

    python3 randomize.py test_data/real_dna.fa -k 3                 # all three methods
    python3 randomize.py test_data/real_protein.fa -k 2 --method euler --seed 7 -o out.fa
    python3 randomize.py in.fa -k 6 --counts full_table.txt --quiet -o out.fa

Options: `-k` word length (1..6 or more), `--method sampling-with|sampling-without|euler|all`, `--seed`,
`--top` (table rows), `--counts FILE` (complete table), `--quiet`, `-o`.
Any alphabet works (DNA, protein, digits and letters: see `test_data/alnum_toy.fa`).

Tests: `python3 run_tests.py` (13 checks, saved in `results/run_tests.txt`).
Experiments: `python3 experiment.py` (accuracy vs k) and `python3 experiment_diversity.py`.
Files: `randomize.py` is the whole program. Test sequences: a 1063-nt gene region and its 320-aa protein from the supplied assembly.
