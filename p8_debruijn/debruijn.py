#!/usr/bin/env python3
"""P8 - Simulate a sequencing project and assemble it with a De Bruijn graph.

Pipeline (each step is one function below):
  1. random_genome()    random DNA with chosen letter frequencies (+ optional repeats)
  2. simulate_reads()   fixed-length reads, chosen coverage and substitution error rate
  3. count_kmers()      cut every read into k-mers
  4. build_graph()      De Bruijn graph: node = (k-1)-mer, edge = k-mer
  5. trace_contigs()    walk the graph; cut contigs wherever a node is ambiguous
  6. report_fragments() list the contigs and the junctions that connect them
  7. plot_contig_graph()(bonus) draw the contigs and their connections

Run  python3 debruijn.py --help  for the command line.
"""
import argparse
import os
import random
import sys
from collections import Counter, defaultdict


# ---------------------------------------------------------------- 1. genome
def random_genome(length, freqs=None, rng=None, repeat_len=0, repeat_copies=0):
    """Random DNA string.

    freqs         dict like {"A":.3,"C":.2,"G":.2,"T":.3}; default uniform.
    repeat_len    length of one repeated segment (0 = no repeats).
    repeat_copies how many copies of that one segment are written into the genome.
    """
    rng = rng or random.Random()
    freqs = freqs or {"A": .25, "C": .25, "G": .25, "T": .25}
    letters = list(freqs)
    weights = [freqs[b] for b in letters]
    genome = rng.choices(letters, weights, k=length)

    if repeat_len > 0 and repeat_copies > 0:
        unit = rng.choices(letters, weights, k=repeat_len)
        # Put the copies in evenly spaced slots so they never overlap each other.
        slot = length // repeat_copies
        for c in range(repeat_copies):
            start = c * slot + rng.randrange(0, max(1, slot - repeat_len))
            genome[start:start + repeat_len] = unit
    return "".join(genome)


# ---------------------------------------------------------------- 2. reads
def simulate_reads(genome, read_len, coverage, error_rate, rng=None):
    """Return (reads, starts).  Reads come from the forward strand only.

    Number of reads N = coverage * G / read_len, start positions uniform.
    Each base is replaced (substitution) with probability error_rate.
    """
    rng = rng or random.Random()
    if read_len > len(genome):
        raise ValueError("read length %d is longer than the genome (%d bp)" % (read_len, len(genome)))
    n_reads = round(coverage * len(genome) / read_len)
    last_start = len(genome) - read_len
    reads, starts = [], []
    for _ in range(n_reads):
        s = rng.randint(0, last_start)
        read = list(genome[s:s + read_len])
        for i in range(read_len):
            if rng.random() < error_rate:
                read[i] = rng.choice([b for b in "ACGT" if b != read[i]])
        reads.append("".join(read))
        starts.append(s)
    return reads, starts


# ---------------------------------------------------------------- 3. k-mers
def count_kmers(reads, k):
    """Counter {kmer: number of times seen} over all reads."""
    counts = Counter()
    for read in reads:
        for i in range(len(read) - k + 1):
            counts[read[i:i + k]] += 1
    return counts


# ---------------------------------------------------------------- 4. graph
class DeBruijnGraph:
    """Nodes are (k-1)-mers; every distinct k-mer is one edge prefix -> suffix."""

    def __init__(self, kmers):
        self.out = defaultdict(set)   # node -> set of successor nodes
        self.inn = defaultdict(set)   # node -> set of predecessor nodes
        for kmer in kmers:
            a, b = kmer[:-1], kmer[1:]
            self.out[a].add(b)
            self.inn[b].add(a)
            self.out[b]               # make sure b exists as a key
            self.inn[a]
        self.nodes = set(self.out) | set(self.inn)

    def is_simple(self, node):
        """True if the node has exactly one way in and one way out (no ambiguity)."""
        return len(self.inn[node]) == 1 and len(self.out[node]) == 1


def build_graph(kmer_counts, min_count=1):
    """Keep k-mers seen at least min_count times (min_count>1 removes many errors)."""
    kept = [k for k, c in kmer_counts.items() if c >= min_count]
    return DeBruijnGraph(kept)


# ---------------------------------------------------------------- 5. contigs
def trace_contigs(graph):
    """Maximal non-branching paths ('unitigs').

    A contig starts at every edge leaving an *ambiguous* node (more than one
    way in or out, or a dead end) and runs until it reaches the next
    ambiguous node.  Each contig is a dict with its sequence and the graph
    nodes where it starts and ends (used later to find connections).
    """
    contigs = []
    used = set()                          # edges (a, b) already walked

    def walk(start, first_next):
        seq = start + first_next[-1]
        used.add((start, first_next))
        cur = first_next
        while graph.is_simple(cur):
            nxt = next(iter(graph.out[cur]))
            used.add((cur, nxt))
            seq += nxt[-1]
            cur = nxt
        return dict(seq=seq, start=start, end=cur)

    for node in sorted(graph.nodes):
        if graph.is_simple(node):
            continue
        for nxt in sorted(graph.out[node]):
            contigs.append(walk(node, nxt))

    # Isolated cycles contain only simple nodes and were never reached above.
    for node in sorted(graph.nodes):
        if graph.is_simple(node):
            nxt = next(iter(graph.out[node]))
            if (node, nxt) not in used:
                c = walk(node, nxt)
                contigs.append(c)

    for i, c in enumerate(contigs):
        c["id"] = "contig%d" % (i + 1)
    return contigs


# ---------------------------------------------------------------- 6. report
def find_connections(contigs):
    """A -> B whenever contig A ends at the node where contig B starts.

    Adjacent contigs share k-1 bases (the junction node)."""
    by_start = defaultdict(list)
    for c in contigs:
        by_start[c["start"]].append(c["id"])
    links = []
    for c in contigs:
        for other in by_start.get(c["end"], []):
            links.append((c["id"], other))
    return links


def report_fragments(contigs, k, out=None):
    """Print contigs (length, sequence start) and the connections between them."""
    out = out or sys.stdout
    links = find_connections(contigs)
    out.write("%d contigs, %d connections (adjacent contigs overlap by k-1 = %d bases)\n"
              % (len(contigs), len(links), k - 1))
    out.write("total length %d\n\n" % sum(len(c["seq"]) for c in contigs))
    for c in contigs:
        s = c["seq"]
        shown = s if len(s) <= 60 else s[:30] + "..." + s[-27:]
        out.write("%-10s len %6d  %s\n" % (c["id"], len(s), shown))
    out.write("\nconnections (from -> to):\n")
    for a, b in links:
        out.write("  %s -> %s\n" % (a, b))
    return links


# ---------------------------------------------------------------- 7. plot
def plot_contig_graph(contigs, path):
    """Bonus: one box per contig (area ~ length), arrows for connections."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import networkx as nx

    G = nx.DiGraph()
    for c in contigs:
        G.add_node(c["id"], length=len(c["seq"]))
    G.add_edges_from(find_connections(contigs))
    lengths = [G.nodes[n]["length"] for n in G]
    sizes = [300 + 1500 * L / max(lengths) for L in lengths]
    pos = nx.spring_layout(G, seed=1, k=1.2)
    fig, ax = plt.subplots(figsize=(9, 7))
    nx.draw_networkx_edges(G, pos, ax=ax, arrows=True, arrowsize=14, node_size=sizes,
                           edge_color="#555", connectionstyle="arc3,rad=0.08")
    nx.draw_networkx_nodes(G, pos, ax=ax, node_size=sizes, node_color="#8ecae6",
                           edgecolors="#023047")
    nx.draw_networkx_labels(G, pos, ax=ax, font_size=7,
                            labels={n: "%s\n%d bp" % (n.replace("contig", "c"), G.nodes[n]["length"]) for n in G})
    ax.set_title("Contig graph: node size ~ contig length, arrows = shared (k-1)-mer junctions")
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- helper
def assemble(reads, k, min_count=1):
    """Convenience wrapper: reads -> contigs."""
    return trace_contigs(build_graph(count_kmers(reads, k), min_count))


def parse_freqs(text):
    """'A=0.3,C=0.2,G=0.2,T=0.3' -> dict (rescaled to sum 1).

    All four letters A, C, G, T must be given; each value must be a number
    >= 0 and they must not all be 0.  Raises ValueError with a readable message.
    """
    freqs = {}
    for item in text.split(","):
        letter, equals, value = item.partition("=")
        letter = letter.strip().upper()
        if not equals or letter not in ("A", "C", "G", "T"):
            raise ValueError("cannot read %r (write it like A=0.3,C=0.2,G=0.2,T=0.3)" % item)
        try:
            freqs[letter] = float(value)
        except ValueError:
            raise ValueError("the value for %s is not a number: %r" % (letter, value))
        if not 0 <= freqs[letter] < float("inf"):
            raise ValueError("the value for %s must be a finite number >= 0" % letter)
    if sorted(freqs) != ["A", "C", "G", "T"]:
        raise ValueError("give all four letters A, C, G and T (use 0 for a missing one)")
    total = sum(freqs.values())
    if total <= 0:
        raise ValueError("the four values cannot all be 0")
    return {b: v / total for b, v in freqs.items()}


def check_arguments(a, ap):
    """Stop with a clear message if the numbers on the command line make no sense."""
    if a.length < 1:
        ap.error("--length must be at least 1")
    if not 1 <= a.read_len <= a.length:
        ap.error("--read-len must be between 1 and the genome length (%d)" % a.length)
    if a.coverage <= 0:
        ap.error("--coverage must be greater than 0")
    if not 0 <= a.error_rate <= 1:
        ap.error("--error-rate must be between 0 and 1")
    if not 2 <= a.k <= a.read_len:
        ap.error("--k must be between 2 and the read length (%d)" % a.read_len)
    if a.min_count < 1:
        ap.error("--min-count must be at least 1")
    if a.repeat_len < 0 or a.repeat_copies < 0:
        ap.error("--repeat-len and --repeat-copies cannot be negative")
    if (a.repeat_len > 0) != (a.repeat_copies > 0):
        ap.error("give --repeat-len and --repeat-copies together (or neither)")
    if a.repeat_len * a.repeat_copies > a.length:
        ap.error("%d copies of a %d bp repeat do not fit into a %d bp genome"
                 % (a.repeat_copies, a.repeat_len, a.length))
    if a.plot and not os.path.isdir(os.path.dirname(a.plot) or "."):
        ap.error("--plot: the folder %r does not exist" % (os.path.dirname(a.plot) or "."))


def main():
    ap = argparse.ArgumentParser(description="Simulate reads from a random genome and assemble with a De Bruijn graph.")
    ap.add_argument("--length", type=int, default=5000, help="genome length")
    ap.add_argument("--freqs", default="A=0.25,C=0.25,G=0.25,T=0.25",
                    help="letter frequencies, all four letters (rescaled to sum 1)")
    ap.add_argument("--repeat-len", type=int, default=0, help="length of one repeated segment")
    ap.add_argument("--repeat-copies", type=int, default=0, help="how many copies of it to plant")
    ap.add_argument("--read-len", type=int, default=100)
    ap.add_argument("--coverage", type=float, default=5.0)
    ap.add_argument("--error-rate", type=float, default=0.0, help="substitution probability per base (0-1)")
    ap.add_argument("--k", type=int, default=25, help="k-mer length (2 .. read length)")
    ap.add_argument("--min-count", type=int, default=1, help="drop k-mers seen fewer times (error filter)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--plot", help="write contig graph PNG here")
    a = ap.parse_args()
    check_arguments(a, ap)
    try:
        freqs = parse_freqs(a.freqs)
    except ValueError as err:
        ap.error("--freqs: %s" % err)

    rng = random.Random(a.seed)
    genome = random_genome(a.length, freqs, rng, a.repeat_len, a.repeat_copies)
    reads, _ = simulate_reads(genome, a.read_len, a.coverage, a.error_rate, rng)
    if not reads:
        sys.exit("error: coverage %g on a %d bp genome gives 0 reads of %d bp; raise --coverage"
                 % (a.coverage, len(genome), a.read_len))
    print("genome %d bp, %d reads of %d bp (coverage %.1f, error rate %g), k=%d"
          % (len(genome), len(reads), a.read_len, a.coverage, a.error_rate, a.k))
    contigs = assemble(reads, a.k, a.min_count)
    report_fragments(contigs, a.k)
    if a.plot and not contigs:
        print("nothing to plot (no k-mer was kept; try a smaller --min-count)")
    elif a.plot:
        try:
            plot_contig_graph(contigs, a.plot)
        except OSError as err:
            sys.exit("error: cannot write the plot: %s" % err)
        print("plot written to", a.plot)


if __name__ == "__main__":
    main()
