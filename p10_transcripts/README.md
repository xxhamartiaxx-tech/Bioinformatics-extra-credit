# P10 – Spliced transcripts with the longest ORF (Python 3)

Needs Python 3.8+ and `../common`. No other packages.

    python3 transcripts.py --dna test_data/constructed_AG_GT.fa                          # assignment motifs: intron = AG...GT
    python3 transcripts.py --dna my.fa --donor GT --acceptor AG --out proteins.fa         # biological motifs
    python3 transcripts.py --dna my.fa --max-intron 0                                     # no splicing: plain longest ORF
    python3 run_tests.py        # 7 checks (results/run_tests.txt), includes a brute-force comparison
    python3 real_genes.py 40 1500   # 40 real genes (results/real_genes.txt, a few seconds)

Options: `--min-intron/--max-intron` (default 30/250), `--allow-open` (accept ORFs without a stop). Output per sequence: ORF length, exon and intron coordinates (1-based), protein.
How it works: a right-to-left dynamic program over (genome position, 0–2 letters of the unfinished codon); the "buffer" is why a codon can straddle a splice junction. The algorithm is explained in the docstring of `transcripts.py`.
Files: `transcripts.py` · `run_tests.py` · `real_genes.py` · `test_data/` · `results/` · `REPORT.md`.
