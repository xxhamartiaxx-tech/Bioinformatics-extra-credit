# PP1 – DNA + protein alignment (Python 3)

## Install
Python 3.8+ only. No packages needed (BLOSUM/PAM files are in `../data/matrices`).

## Run
    python3 dna_protein_align.py --dna test_data/dna_intron44.fa --protein test_data/protein.fa --mode both
Options: `--matrix` (name or path of an NCBI-format file), `--gap-open 11 --gap-extend 1`
(a gap of length L costs open + extend*L), `--frame-open 12` (cost of switching reading frame),
`--frame-extend 0` (0 = length independent; >0 = affine, the bonus), `--mode local|global|both`, `--width`.

## Tests
    python3 run_tests.py          # 9 checks with known answers, incl. comparison with a plain Smith-Waterman
    python3 real_gene_test.py 40 7 12   # real genes: n_genes seed frame_open  (needs ../data/real_assembly)
Expected output of both is saved in `results/`.

## Files
`dna_protein_align.py` program · `make_test_data.py` builds `test_data/` · `test_data/expected.txt` known answers · `REPORT.md`
