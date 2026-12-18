# PP2 – n non-intersecting suboptimal alignments (Python 3)

Install: Python 3.8+ only (matrices live in `../data/matrices`).

Run:

    python3 suboptimal.py --seq1 test_data/repeat_protein.fa --seq2 test_data/domain_query.fa -n 3
    python3 suboptimal.py --seq1 test_data/repeat_protein.fa -n 4          # no --seq2: sequence against itself
    python3 suboptimal.py --seq1 test_data/dna_repeat.fa --seq2 test_data/dna_query.fa \
            --matrix NUC.4.4 --gap-open 5 --gap-extend 2 -n 3

Options: `--matrix` (any NCBI-format file: BLOSUM62, PAM250, NUC.4.4, ...; without it the program uses NUC.4.4 with gaps 5+2L when the
sequences look like DNA and BLOSUM62 with 11+1L otherwise), `--gap-open`, `--gap-extend`
(a gap of length L costs open + extend*L), `-n`, `--used-score` (score given to already used pairs, default 0), `--width`.

Tests: `python3 run_tests.py` (9 checks plus one INFO line, expected output in `results/run_tests.txt`);
`python3 null_scores.py` shows how big scores of meaningless alignments are.
Test data are built by `make_test_data.py` (seeded). Files: `suboptimal.py` is the whole program (about 190 lines).
