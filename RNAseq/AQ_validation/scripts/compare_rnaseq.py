import csv
from pathlib import Path

original = Path("/scratch/grp/msc_appbio/methanol_assimilation/results/RNAseq")
validation = Path("STAR")

samples = [
    "SRR11318268",
    "SRR11318269",
    "SRR11318270",
    "SRR11318271"
]

metrics = [
    "Number of input reads",
    "Uniquely mapped reads number",
    "Uniquely mapped reads %",
    "% of reads mapped to multiple loci"
]

# Read STAR alignment statistics.
def read_log(path):
    results = {}
    for line in path.read_text().splitlines():
        if "|" in line:
            key, value = line.split("|", 1)
            results[key.strip()] = value.strip()
    return results

# Extract reverse-stranded counts, excluding summary rows.
def read_counts(path):
    return {
        row[0]: int(row[3])
        for row in csv.reader(
            path.read_text().splitlines(), delimiter="\t"
        )
        if not row[0].startswith("N_")
    }

# Load the original gene count matrix.
with open(original / "gene_counts.tsv") as f:
    matrix = list(csv.DictReader(f, delimiter="\t"))

with open("alignment_comparison.tsv", "w") as a, \
     open("gene_count_comparison.tsv", "w") as g:

    aw = csv.writer(a, delimiter="\t")
    gw = csv.writer(g, delimiter="\t")

    aw.writerow(["Sample", "Metric", "Original", "Validation", "Match"])
    gw.writerow(["Sample", "Genes", "Matching", "Matrix_match_percent"])

    for sample in samples:
        old = read_log(original / "STAR" / f"{sample}_Log.final.out")
        new = read_log(validation / f"{sample}_Log.final.out")

        for metric in metrics:
            aw.writerow([
                sample, metric, old[metric],
                new[metric], old[metric] == new[metric]
            ])

        counts = read_counts(
            validation / f"{sample}_ReadsPerGene.out.tab"
        )

        expected = {
            row["gene_id"]: int(row[sample])
            for row in matrix
        }

        genes = set(counts) | set(expected)
        matching = sum(
            counts.get(gene) == expected.get(gene)
            for gene in genes
        )

        percentage = 100 * matching / len(genes)

        gw.writerow([sample, len(genes), matching, percentage])
        print(f"{sample}: {percentage:.2f}% matching gene counts")

print("Comparison completed.")
