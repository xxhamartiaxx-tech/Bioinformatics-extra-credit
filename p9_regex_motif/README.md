# P9 – Shortest regular expression that separates an alignment from scrambled sequences (Python 3)

Needs Python 3.8+ and `../common` (FASTA reader). No other packages.

    python3 build_test_data.py                                          # real test alignment -> test_data/walkerA_windows.fa
    python3 regex_motif.py --alignment test_data/walkerA_windows.fa     # one split: train 80 % / test 20 %
    python3 regex_motif.py --alignment test_data/walkerA_windows.fa --cv 5            # 5-fold cross validation
    python3 regex_motif.py --alignment FILE --classes none --fold 0.5                 # no equivalence classes, 50 % training
    python3 regex_motif.py --alignment FILE --classes "ILMV,DENQ,HKR,ST,AG,FWY,C,P"   # your own classes (default shown)
    python3 run_tests.py            # 16 checks  (results/run_tests.txt)
    python3 experiment.py 20        # training-fraction and classes experiments (about 1 min)

Input: FASTA, equal-length aligned sequences (the alignment columns). A gap `-` or any other non-amino-acid symbol such as `X` is treated as one more letter (shown as `\-` in a regex), so gapped alignments work, but the regex then describes the aligned rows, not the gap-free sequences. Output: the regex, its length (number of positions),
precision/recall/F1 on held-out sequences vs. an equal number of scrambled ones.

How it works (details in the docstring at the top of `regex_motif.py`): positives = the alignment sequences; negatives = each sequence shuffled
(same composition). A regex is one token per consecutive column; a token is a set of equivalence-class "units", so a class can never be split.
A genetic algorithm maximizes training F1 minus 0.002 per position, so the shortest of the equally good regexes wins; a final greedy pass turns
unnecessary columns into wildcards (`.`). `re.search` decides a match. Files: `regex_motif.py` · `build_test_data.py` · `experiment.py` · `run_tests.py` · `results/` · `REPORT.md`.
