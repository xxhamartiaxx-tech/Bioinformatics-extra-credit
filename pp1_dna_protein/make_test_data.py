#!/usr/bin/env python3
"""Generate PP1 test data with a known answer.

protein.fa   : 120-residue random protein (the *query*)
dna_simple.fa: back-translation (random codons) with 90 nt random flank each side
dna_frameshift.fa: same, but a 1-nt insertion in the middle of the coding region
dna_intron.fa    : same, but a 45-nt intron-like insertion (GT...AG) after residue 60
The true coding coordinates are written to expected.txt
"""
import os, random, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from bioutil import write_fasta, CODON_TABLE, AMINO
random.seed(11)
back = {}
for c, a in CODON_TABLE.items():
    back.setdefault(a, []).append(c)
def rnd(n): return "".join(random.choice("ACGT") for _ in range(n))
prot = "M" + "".join(random.choice(AMINO) for _ in range(119))
cds = "".join(random.choice(back[a]) for a in prot)
l, r = rnd(90), rnd(90)
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "test_data")
write_fasta([("query_protein synthetic 120aa", prot)], os.path.join(out, "protein.fa"))
write_fasta([("dna_simple coding at 91-450", l + cds + r)], os.path.join(out, "dna_simple.fa"))
cut = 3 * 60                          # one extra base between codon 60 and 61
fs = cds[:cut] + "A" + cds[cut:]
write_fasta([("dna_frameshift +1nt after codon 60", l + fs + r)], os.path.join(out, "dna_frameshift.fa"))
cut2 = 3 * 60 + 1                     # one extra base INSIDE codon 61 (codon is destroyed)
fs2 = cds[:cut2] + "A" + cds[cut2:]
write_fasta([("dna_frameshift_midcodon +1nt inside codon 61", l + fs2 + r)], os.path.join(out, "dna_frameshift_midcodon.fa"))
intron = "GT" + rnd(41) + "AG"        # 45 nt (multiple of 3: same frame class but flat jump or X gap)
intr2 = "GT" + rnd(40) + "AG"         # 44 nt (frame changes)
bound = 3 * 60
write_fasta([("dna_intron45 intron after codon 60", l + cds[:bound] + intron + cds[bound:] + r)], os.path.join(out, "dna_intron45.fa"))
write_fasta([("dna_intron44 intron after codon 60", l + cds[:bound] + intr2 + cds[bound:] + r)], os.path.join(out, "dna_intron44.fa"))
# for global-mode tests: no flanks
write_fasta([("dna_cds_only coding region only (360 nt)", cds)], os.path.join(out, "dna_cds_only.fa"))
write_fasta([("dna_cds_intron44 cds + 44nt intron after codon 60, no flanks", cds[:bound] + intr2 + cds[bound:])], os.path.join(out, "dna_cds_intron44.fa"))
with open(os.path.join(out, "expected.txt"), "w") as fh:
    fh.write("coding region in dna_simple: 91-450 (frame 1 of 91 => frame 2: (91-1)%3+1 = 1)\n")
    fh.write("dna_frameshift: 1 nt inserted after nt 270 -> segments 91-270 (frame 1) and 272-451 (frame 2), 120/120 identities\ndna_frameshift_midcodon: insertion inside codon 61 -> that codon cannot be aligned; 119/120 identities\n")
    fh.write("dna_intron44: exon1 91-270, intron 271-314, exon2 315-494\n")
    fh.write("dna_cds_only (global): 1-360, 120/120 identities; dna_cds_intron44 (global): exons 1-180 and 225-404\n")
    fh.write("dna_intron45: exon1 91-270, intron 271-315, exon2 316-495\n")
