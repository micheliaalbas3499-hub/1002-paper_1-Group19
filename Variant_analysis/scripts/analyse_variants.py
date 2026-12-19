
import csv
import subprocess

# Input files and gene coordinates
reference = "reference/GCA_000269885.1_ASM26988v1_genomic.fna"
variants = "WGS/Variant_analysis/results/YGR067C_variants.csv"
output = "WGS/Variant_analysis/results/codon_analysis.csv"

start = 622090
end = 624504
contig = "CM001528.1"

# Extract the YGR067C reference sequence
fasta = subprocess.check_output([
    "./envs/fig2b_mamba/bin/samtools",
    "faidx", reference, f"{contig}:{start}-{end}"
], text=True)

seq = "".join(fasta.splitlines()[1:]).upper()

# Convert to the coding strand
complement = str.maketrans("ACGT", "TGCA")
cds = seq.translate(complement)[::-1]

samples = ["yMCa", "yMCb", "yMCc"]
stops = {"TAA", "TAG", "TGA"}

results = []

# Read the validated variant calls
with open(variants) as f:
    for row in csv.DictReader(f):

        if row["FILTER"] != "PASS":
            continue

        pos = int(row["POS"])
        ref = row["REF"]
        alt = row["ALT"]
        offset = pos - start

        # Verify the reference allele
        assert seq[offset:offset+len(ref)] == ref

        # Apply each variant individually
        mutant = seq[:offset] + alt + seq[offset+len(ref):]
        mutant_cds = mutant.translate(complement)[::-1]

        # Locate the deleted nucleotide
        affected_pos = pos
        if ref == "AT" and alt == "A":
            affected_pos += 1

        # Calculate coding and codon positions
        cds_pos = end - affected_pos + 1
        codon = (cds_pos - 1) // 3 + 1
        i = (codon - 1) * 3

        ref_codon = cds[i:i+3]
        alt_codon = mutant_cds[i:i+3]

        # Classify the individual variant
        if (len(ref) - len(alt)) % 3 != 0:
            effect = "Frameshift"
        elif alt_codon in stops:
            effect = "Stop gained"
        else:
            effect = "Substitution"

        # Record the samples carrying the variant
        for sample in samples:
            if row[f"{sample}_GT"] == "1":
                results.append([
                    sample, pos, affected_pos, ref, alt,
                    cds_pos, codon, ref_codon, alt_codon,
                    effect
                ])

# Save the calculated results
with open(output, "w", newline="") as f:
    writer = csv.writer(f)

    writer.writerow([
        "Sample", "VCF_position", "Affected_position",
        "REF", "ALT", "CDS_position", "Codon_position",
        "Reference_codon", "Mutant_codon", "Effect"
    ])

    writer.writerows(results)

print("Variant analysis completed.")
print("Results saved to:", output)
