#!/usr/bin/env python3
"""Test data for PP2 (seeded, so reproducible).

repeat_protein.fa : two diverged copies (~75% identity) of a 60-residue domain separated by
                    random linkers: flank1 + D1 + linker + D2 + flank2   (self-alignment finds the repeat)
domain_query.fa   : one more copy of the domain (mutated) -> two good hits in repeat_protein
dna_repeat.fa / dna_query.fa : the same idea for DNA (80-nt repeat unit, 2 copies)
"""
import os, random, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from bioutil import write_fasta, AMINO
random.seed(21)
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "test_data")
rnd = lambda alpha, n: "".join(random.choice(alpha) for _ in range(n))
def mutate(s, rate, alpha):
    return "".join(random.choice(alpha) if random.random() < rate else c for c in s)
dom = rnd(AMINO, 60)
d1, d2 = mutate(dom, 0.20, AMINO), mutate(dom, 0.25, AMINO)
prot = rnd(AMINO, 40) + d1 + rnd(AMINO, 50) + d2 + rnd(AMINO, 40)
write_fasta([("repeat_protein two copies of a 60-aa domain at 41-100 and 151-210", prot)], os.path.join(out, "repeat_protein.fa"))
write_fasta([("domain_query mutated domain copy", mutate(dom, 0.15, AMINO))], os.path.join(out, "domain_query.fa"))
unit = rnd("ACGT", 80)
u1, u2 = mutate(unit, 0.05, "ACGT"), mutate(unit, 0.08, "ACGT")
dna = rnd("ACGT", 60) + u1 + rnd("ACGT", 70) + u2 + rnd("ACGT", 60)
write_fasta([("dna_repeat two copies of an 80-nt unit at 61-140 and 211-290", dna)], os.path.join(out, "dna_repeat.fa"))
write_fasta([("dna_query unit copy", mutate(unit, 0.04, "ACGT"))], os.path.join(out, "dna_query.fa"))
