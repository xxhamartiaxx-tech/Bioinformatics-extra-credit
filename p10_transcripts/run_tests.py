#!/usr/bin/env python3
"""Self-checking tests for P10.  python3 run_tests.py  (exit code 0 = pass)"""
import os, random, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "common"))
sys.path.insert(0, here)
from bioutil import CODON_TABLE, STOPS, write_fasta
from transcripts import longest_orf, candidate_introns

fails = 0
def check(name, cond, info=""):
    global fails
    print(("PASS  " if cond else "FAIL  ") + name + ("  " + info if info else ""))
    fails += 0 if cond else 1

def translate(s):
    return "".join(CODON_TABLE[s[i:i + 3]] for i in range(0, len(s) - 2, 3))

# ---------- brute force reference (tiny inputs) ----------
def all_splicings(dna, introns, pos=0, kept=()):
    """Yield every list of kept genomic positions: at each position either keep
    the nucleotide or skip an intron that starts there (same moves as the DP)."""
    if pos >= len(dna):
        yield kept
        return
    yield from all_splicings(dna, introns, pos + 1, kept + (pos,))
    for e in introns.get(pos, ()):
        yield from all_splicings(dna, introns, e + 1, kept)

def brute_longest(dna, introns):
    best = 0
    for kept in all_splicings(dna, introns):
        s = "".join(dna[p] for p in kept)
        for i in range(len(s) - 2):
            # ATG must be contiguous in the genome
            if s[i:i + 3] == "ATG" and kept[i + 2] == kept[i] + 2:
                n = 0
                for j in range(i, len(s) - 2, 3):
                    if s[j:j + 3] in STOPS:
                        best = max(best, n)
                        break
                    n += 1
    return best

random.seed(4)
ok = True
for trial in range(300):
    dna = "".join(random.choice("ACGT") for _ in range(random.randint(25, 48)))
    r = longest_orf(dna, "AG", "GT", min_intron=4, max_intron=12)
    ref = brute_longest(dna, candidate_introns(dna, "AG", "GT", 4, 12))
    got = r["codons"] if r else 0
    if got != ref:
        ok = False
        print("mismatch", dna, got, ref)
        break
check("300 random short sequences: DP ORF length equals brute-force enumeration of all splicings", ok)

# ---------- constructed gene with an intron that blocks the ORF ----------
random.seed(9)
def rnd(n): return "".join(random.choice("ACGT") for _ in range(n))
def make_gene(donor, acceptor):
    exon1 = "ATG" + "GCT" * 20          # M A20 (no stops in any phase of this repeat in frame 0)
    exon2 = "AAG" * 15 + "TGA"         # K15 stop
    # the intron body is plain C's on purpose: a random body can contain further donor/acceptor
    # motifs, which gives the DP other (even longer) legal splicings than the one we planted
    for n_c in range(36, 60):
        mid = "C" * n_c
        intron = donor + mid + acceptor
        # keep only introns that put stops into the unspliced reading (so splicing is required)
        full = exon1 + intron + exon2
        unspliced = longest_orf(full, donor, acceptor, 30, 0)
        if unspliced is None or unspliced["codons"] < 30:
            return rnd(12).replace("ATG", "CCC") + exon1 + intron + exon2 + rnd(9).replace("ATG", "CCC"), exon1, exon2
    raise RuntimeError("no suitable intron length")
dna, e1, e2 = make_gene("AG", "GT")
r = longest_orf(dna, "AG", "GT", 30, 100)
expected = translate(e1) + translate(e2[:-3])
check("constructed gene, assignment motifs AG..GT: spliced ORF is the 36-residue protein",
      r is not None and r["protein"][:36] == expected and r["protein"][:36] == expected, "%d aa" % (len(r["protein"]) if r else 0))
dna2, e1, e2 = make_gene("GT", "AG")
r2 = longest_orf(dna2, "GT", "AG", 30, 100)
check("same with biological motifs GT..AG", r2 is not None and r2["protein"][:36] == translate(e1) + translate(e2[:-3]))
write_fasta([("constructed_gene_AG_GT exon1=ATG+GCTx20 intron=AG..GT exon2=AAGx15+TGA", dna)], os.path.join(here, "test_data", "constructed_AG_GT.fa"))
write_fasta([("constructed_gene_GT_AG", dna2)], os.path.join(here, "test_data", "constructed_GT_AG.fa"))

# ---------- codon split across a junction ----------
# ATG GCT*8 GC | intron | T AAA*8 TGA : the codon GCT spans the junction
exon1, exon2 = "CCATG" + "GCT" * 8 + "GC", "T" + "AAA" * 8 + "TGAGG"
intron = "AG" + "C" + "TAA" + "CTAA" + "CTAA" + "C" * 6 + "GT"   # stops in every frame, no other AG/GT:
#                                                     # the planted splicing is the only way to a long ORF
r3 = longest_orf(exon1 + intron + exon2, "AG", "GT", 10, 100)
check("codon spanning a splice junction is read correctly (M A9 K8)", r3 is not None and r3["protein"] == "M" + "A" * 9 + "K" * 8, r3 and r3["protein"])

# ---------- no ATG / no stop ----------
check("sequence without ATG gives None", longest_orf("CCCCCCCCCCCC") is None)
check("ORF without stop is rejected by default", longest_orf("ATGAAAAAAAAA") is None)
check("--allow-open accepts it", longest_orf("ATGAAAAAAAAA", require_stop=False)["protein"] == "MKKK")
print("\n%d failure(s)" % fails)
sys.exit(1 if fails else 0)
