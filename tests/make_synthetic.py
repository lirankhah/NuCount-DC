#!/usr/bin/env python3
"""Create a tiny synthetic data set for the NuCount-DC smoke test.

Writes three random 20 kb references (references/*.fna) and a FASTQ file of
200-bp error-free reads (sample.fastq). Reads are drawn from the first
reference, whose file name uses the UTI89 assembly prefix so that
evaluate_assignments can recognise the generating genome from the read name.
This data set only checks that the programs run; it is not a benchmark.
"""
import os, random, sys

out = sys.argv[1] if len(sys.argv) > 1 else "smoke"
random.seed(1)
os.makedirs(os.path.join(out, "references"), exist_ok=True)
names = ["GCF_000013265.1_ASM1326v1_genomic", "SYNTH_B_genomic", "SYNTH_C_genomic"]
genomes = {}
for n in names:
    g = "".join(random.choice("ACGT") for _ in range(20000))
    genomes[n] = g
    with open(os.path.join(out, "references", n + ".fna"), "w") as f:
        f.write(">" + n + "\n")
        for i in range(0, len(g), 80):
            f.write(g[i:i + 80] + "\n")
src = names[0]
with open(os.path.join(out, "sample.fastq"), "w") as f:
    for k in range(300):
        p = random.randrange(0, 20000 - 200)
        s = genomes[src][p:p + 200]
        f.write(f"@{src}-{k}/1\n{s}\n+\n{'I' * 200}\n")
print("wrote", out)
