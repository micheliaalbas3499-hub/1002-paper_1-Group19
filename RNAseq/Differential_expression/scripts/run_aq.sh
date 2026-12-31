#!/usr/bin/env bash
set -euo pipefail

# Submit from the copied Differential_expression directory.
work="${SLURM_SUBMIT_DIR:-$PWD}"
raw="${RNA_FASTQ_DIR:-$work/raw}"
ref="$work/reference"
if [[ -d "$work/aq_env/bin" ]]; then
    export PATH="$work/aq_env/bin:$PATH"
fi

# Check the eight input files before indexing or alignment.
(cd "$raw" && md5sum -c "$work/input/fastq.md5")

mkdir -p "$work"/{bam,input,logs,results}

echo "Building S288C index"
hisat2-build -p 8 "$ref/S288C.fa" "$ref/s288c"

bams=()
for sample in SRR11318268 SRR11318269 SRR11318270 SRR11318271; do
    echo "Aligning $sample"
    bam="$work/bam/$sample.bam"

    hisat2 -p 6 -x "$ref/s288c" \
        -1 "$raw/${sample}_1.fastq.gz" \
        -2 "$raw/${sample}_2.fastq.gz" \
        2> "$work/logs/$sample.hisat2.log" |
        samtools sort -@ 1 -o "$bam" -

    samtools quickcheck -v "$bam"
    bams+=("$bam")
done

echo "Counting fragments per gene"
featureCounts -T 8 -p --countReadPairs -B -s 2 \
    -t exon -g gene_id -a "$ref/S288C.gtf" \
    -o "$work/results/featurecounts.txt" "${bams[@]}"

awk -F '\t' '
BEGIN { OFS="\t" }
/^#/ { next }
NF != 10 { exit 1 }
$1 == "Geneid" {
    print "gene_id","SRR11318268","SRR11318269","SRR11318270","SRR11318271"
    next
}
{ print $1,$7,$8,$9,$10 }
' "$work/results/featurecounts.txt" > "$work/input/counts.tsv"

test "$(wc -l < "$work/input/counts.tsv")" -gt 1
echo "Count matrix ready: $work/input/counts.tsv"
