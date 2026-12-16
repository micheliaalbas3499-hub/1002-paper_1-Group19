#!/usr/bin/env bash
set -euo pipefail

# Run from the CREATE HPC project root after exporting the YGR067C variant CSV.
tools=./envs/fig2b_mamba/bin
reference=reference/GCA_000269885.1_ASM26988v1_genomic.fna
variants=results/fig2b/YGR067C_variants.csv
output=results/fig2b/predicted_lengths.csv

for path in "$reference" "$reference.fai" "$variants"; do
    if [[ ! -s "$path" ]]; then
        printf 'Required file missing or empty: %s\n' "$path" >&2
        exit 1
    fi
done

"$tools/python" - "$tools/samtools" "$reference" "$variants" <<'PY' | tee "$output"
import csv
import subprocess
import sys

samtools, reference_file, variant_file = sys.argv[1:]
contig = "CM001528.1"
start, end = 622090, 624504
samples = ("yMCa", "yMCb", "yMCc", "yeCa", "yeCb", "yeCc")
complement = str.maketrans("ACGT", "TGCA")
stop_codons = {"TAA", "TAG", "TGA"}

fasta = subprocess.check_output(
    [samtools, "faidx", reference_file, f"{contig}:{start}-{end}"], text=True
)
reference = "".join(fasta.splitlines()[1:]).upper()
if len(reference) != end - start + 1 or set(reference) - set("ACGT"):
    raise ValueError("Unexpected reference sequence for the CDS interval")

with open(variant_file, encoding="utf-8-sig", newline="") as stream:
    calls = sorted(csv.DictReader(stream), key=lambda row: int(row["POS"]), reverse=True)


def sequence_for(sample):
    sequence = reference
    next_offset = len(sequence)
    for row in calls:
        if row["CHROM"] != contig or row["FILTER"] != "PASS":
            continue
        gt = row[f"{sample}_GT"]
        if gt == "0":
            continue
        if gt != "1" or set(row["ALT"]) - set("ACGT"):
            raise ValueError(f"Unsupported genotype or ALT for {sample} at {row['POS']}")
        offset = int(row["POS"]) - start
        reference_allele = row["REF"]
        right = offset + len(reference_allele)
        if offset < 0 or right > next_offset or sequence[offset:right] != reference_allele:
            raise ValueError(f"Reference mismatch or overlapping variants for {sample} at {row['POS']}")
        sequence = sequence[:offset] + row["ALT"] + sequence[right:]
        next_offset = offset
    return sequence


def count_before_stop(plus_strand_sequence):
    cds = plus_strand_sequence.translate(complement)[::-1]
    if not cds.startswith("ATG"):
        raise ValueError("Expected a start codon at the beginning of the CDS")
    for i in range(0, len(cds) - 2, 3):
        if cds[i:i + 3] in stop_codons:
            return i // 3
    raise ValueError("No in-frame stop codon found in the CDS interval")


lengths = [("reference", count_before_stop(reference))]
lengths.extend((sample, count_before_stop(sequence_for(sample))) for sample in samples)
writer = csv.writer(sys.stdout, lineterminator="\n")
writer.writerow(("Sample", "First_stop_codon", "Predicted_protein_aa"))
for sample, length in lengths:
    writer.writerow((sample, length + 1, length))
PY

printf 'Saved to %s\n' "$output"
