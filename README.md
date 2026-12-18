# Programming projects PP1–P10 (Python 3)

Each folder holds the code, `run_tests.py` (all pass; output in `results/run_tests.txt`), experiments in `results/`, a `README.md` (how to run) and a `REPORT.md` (task, method, results, discussion).
Shared code: `common/` (FASTA, substitution matrices, genetic code, the Augustus gene loader). Data: `data/` (matrices; the supplied assembly and `augustus.gtf`).
Needs Python 3.8+, numpy, scipy, matplotlib, networkx. Run each project from inside its own folder.

| # | Folder | Topic |
|---|---|---|
| PP1 | `pp1_dna_protein` | DNA-vs-protein alignment with frameshifts/introns |
| PP2 | `pp2_suboptimal` | suboptimal alignments |
| PP3 | `pp3_randomize` | k-mer preserving randomization |
| PP4 | `pp4_markov` | Markov models of order 0–4 |
| PP5 | `pp5_evolution` | evolution simulation (PAM1 model, trees) |
| PP6 | `pp6_trees` | parsimony vs UPGMA |
| P7 | `p7_tree_arrangement` | leaf order of a tree: greedy vs GA vs exact |
| P8 | `p8_debruijn` | De Bruijn assembly, Lander–Waterman |
| P9 | `p9_regex_motif` | learning regex motifs |
| P10 | `p10_transcripts` | longest spliced ORF |

Honest notes: BLAST/NCBI were not reachable, so the real-data tests use the supplied Augustus annotation and my own aligner as the reference. Some code (PP2–PP4 modules, P8 simulator, first drafts of P9/P10) was
started by helper agents that stopped on a rate limit; I reviewed, tested and corrected it (e.g. the Lander–Waterman overlap threshold in P8, an endless loop in the P9 pruner).

## Putting it on GitHub (the assignment prefers a public repository)

    cd bioinfo_projects
    git init && git add . && git commit -m "Programming projects PP1-P10"
    # create an empty PUBLIC repository on github.com, then:
    git branch -M main
    git remote add origin https://github.com/<your-name>/<repo-name>.git
    git push -u origin main

The two real-data files in `data/real_assembly/` are 39 MB and 14 MB, below GitHub's 100 MB file limit.
Each report has a short paraphrase of the question under "Task"; paste the exact wording from your assignment sheet there if you want the original text in the report.
