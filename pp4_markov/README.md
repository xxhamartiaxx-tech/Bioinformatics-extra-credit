# PP4 – Sequence evolution: Markov models of DNA and protein (Python 3)

Install: Python 3.8+, `scipy` (only for the chi-square p-value: `pip install scipy`).

Pipeline (each step is a separate, short script; results are saved in `results/`):

    python3 select_training.py --kind dna     --n-train 300 --n-test 100   # choose non-redundant sequences
    python3 select_training.py --kind protein --n-train 500 --n-test 150
    python3 markov.py build --train test_data/dna_train.fa --order 4 --alphabet dna --out model.json
    python3 markov.py generate --model model.json --length 240 --n 2 --seed 1 > generated.fa
    python3 evaluate.py --kind dna     --max-order 4 --max-word 4 --reps 200 --n-seq 30     # chi-square tests
    python3 evaluate.py --kind protein --max-order 3 --max-word 3 --reps 200 --n-seq 40
    python3 power_scan.py dna ; python3 power_scan.py protein                              # effect of sample size
    python3 bits_per_letter.py                                                             # held-out log-likelihood
    python3 run_tests.py                                                                   # 9 known-answer tests

Files: `markov.py` (model, 146 lines) · `redundancy.py` (similarity filter) · `select_training.py` ·
`evaluate.py` (chi-square test) · `test_data/` (train / held-out A / held-out B FASTA) · `REPORT.md`.
Training data come from the supplied assembly (DNA windows) and the Augustus proteins; no internet access is needed.
