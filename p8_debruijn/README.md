# P8 – De Bruijn graph assembler and Lander–Waterman test (Python 3)

Needs Python 3.8+, `numpy`, `networkx`, `matplotlib` (the last two only for `--plot`).

## Run

    python3 debruijn.py --length 3000 --read-len 100 --coverage 8 --k 25            # simulate + assemble + report
    python3 debruijn.py --length 3000 --repeat-len 150 --repeat-copies 2 --coverage 8 --k 25 \
                        --plot results/example_contig_graph.png                      # bonus: repeat + graph picture
    python3 debruijn.py --error-rate 0.005 --min-count 2                            # errors, k-mers seen once dropped
    python3 run_tests.py            # 14 checks (output in results/run_tests.txt)
    python3 lander_waterman.py 30   # the experiments in REPORT.md, 30 replicates (about 2-3 min)
    python3 check_assumptions.py    # independent check of the overlap threshold and of the refined formula (30 s)

## What the program does (the task)

1. `random_genome(length, freqs, repeat_len, repeat_copies)` – random DNA with chosen letter frequencies; bonus: a random
   repeat of the given length is pasted in the given number of copies.
2. `simulate_reads(genome, read_len, coverage, error_rate)` – N = coverage·G/read_len reads from random positions, substitution errors.
3. `count_kmers(reads, k)` – all k-mers with counts.
4. `build_graph(kmers, min_count)` – nodes are (k-1)-mers, each k-mer is an edge.
5. `trace_contigs(graph)` – walks along unambiguous paths and cuts at nodes with more than one way in or out (branches).
6. `report_fragments(...)` – lists contigs (length, sequence) and the connections between them (contigs share k-1 bases).
7. Bonus `plot_contig_graph` – contigs as circles sized by length, arrows for connections (`results/example_contig_graph.png`).

Files: `debruijn.py` · `lander_waterman.py` (experiments) · `check_assumptions.py` · `run_tests.py` · `results/` · `REPORT.md`.
