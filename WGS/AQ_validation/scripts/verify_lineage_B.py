import subprocess

# Reference genome and YGR067C coordinates
ref = "reference/GCA_000269885.1_ASM26988v1_genomic.fna"

fasta = subprocess.check_output([
    "./envs/fig2b_mamba/bin/samtools",
    "faidx", ref, "CM001528.1:622090-624504"
], text=True)

seq = "".join(fasta.splitlines()[1:]).upper()

# Verify and apply the lineage B nucleotide deletion
offset = 622628 - 622090
assert seq[offset] == "T"
mutant = seq[:offset] + seq[offset+1:]

# Reverse complement because YGR067C is on the reverse strand
comp = str.maketrans("ACGT", "TGCA")
ref_cds = seq.translate(comp)[::-1]
mut_cds = mutant.translate(comp)[::-1]

print("Reference CDS length:", len(ref_cds))
print("Lineage B CDS length:", len(mut_cds))

# Compare codons surrounding the premature stop
print("\nCodon comparison:")
print("Position\tReference\tLineage B")

for n in range(640, 651):
    i = (n-1)*3
    print(n, ref_cds[i:i+3], mut_cds[i:i+3], sep="\t")

# Identify the first in-frame stop codon
for name, cds in [("Reference", ref_cds), ("Lineage B", mut_cds)]:
    for i in range(0, len(cds)-2, 3):
        if cds[i:i+3] in ("TAA", "TAG", "TGA"):
            print(name, "first stop:", i//3+1,
                  "protein length:", i//3)
            break
