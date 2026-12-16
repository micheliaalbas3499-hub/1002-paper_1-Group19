#!/bin/bash -l
#SBATCH --partition=cpu
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --job-name=fig2b_pipeline
#SBATCH --output=logs/%x_%j.out

set -euo pipefail

ROOT="${SLURM_SUBMIT_DIR:-$PWD}"
ENV_DIR="$ROOT/envs/fig2b_mamba"
REF_DIR="$ROOT/reference"
RAW_DIR="$ROOT/raw/wgs"
TRIM_DIR="$ROOT/trimmed"
ALIGN_DIR="$ROOT/alignment"
QC_DIR="$ROOT/qc"
VAR_DIR="$ROOT/variants"

export PATH="$ENV_DIR/bin:$PATH"

for tool in fastqc fastp bwa samtools bcftools multiqc; do
    command -v "$tool" >/dev/null 2>&1 || {
        echo "ERROR: $tool is unavailable in $ENV_DIR" >&2
        exit 1
    }
done

test -f "$RAW_DIR/DOWNLOAD_COMPLETE" || {
    echo "ERROR: FASTQ download or MD5 validation is incomplete" >&2
    exit 1
}

mkdir -p "$REF_DIR" "$TRIM_DIR" "$ALIGN_DIR" \
    "$QC_DIR/raw" "$QC_DIR/trimmed" "$QC_DIR/multiqc" "$VAR_DIR"

REF_PREFIX=GCA_000269885.1_ASM26988v1
REF_FASTA="$REF_DIR/${REF_PREFIX}_genomic.fna"
REF_GFF="$REF_DIR/${REF_PREFIX}_genomic.gff"
REF_BASE=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/269/885/GCA_000269885.1_ASM26988v1

if [[ ! -s "$REF_FASTA" ]]; then
    wget -c "$REF_BASE/${REF_PREFIX}_genomic.fna.gz" -O "$REF_FASTA.gz"
    gzip -dc "$REF_FASTA.gz" > "$REF_FASTA"
fi

if [[ ! -s "$REF_GFF" ]]; then
    wget -c "$REF_BASE/${REF_PREFIX}_genomic.gff.gz" -O "$REF_GFF.gz"
    gzip -dc "$REF_GFF.gz" > "$REF_GFF"
fi

if [[ ! -s "$REF_FASTA.bwt" ]]; then
    bwa index "$REF_FASTA"
fi
samtools faidx "$REF_FASTA"

fastqc --threads 8 --outdir "$QC_DIR/raw" "$RAW_DIR"/*.fastq.gz

declare -A SAMPLE_BY_RUN=(
    [SRR11318249]=yMCa
    [SRR11318248]=yMCb
    [SRR11318247]=yMCc
    [SRR11318252]=yeCa
    [SRR11318251]=yeCb
    [SRR11318250]=yeCc
)

RUNS=(
    SRR11318249 SRR11318248 SRR11318247
    SRR11318252 SRR11318251 SRR11318250
)

for run in "${RUNS[@]}"; do
    sample=${SAMPLE_BY_RUN[$run]}
    r1="$RAW_DIR/${run}_1.fastq.gz"
    r2="$RAW_DIR/${run}_2.fastq.gz"
    t1="$TRIM_DIR/${sample}_R1.fastq.gz"
    t2="$TRIM_DIR/${sample}_R2.fastq.gz"
    bam="$ALIGN_DIR/${sample}.sorted.bam"

    test -s "$r1" && test -s "$r2"

    if [[ ! -s "$t1" || ! -s "$t2" ]]; then
        fastp \
            --in1 "$r1" --in2 "$r2" \
            --out1 "$t1" --out2 "$t2" \
            --detect_adapter_for_pe \
            --thread 8 \
            --html "$QC_DIR/trimmed/${sample}.fastp.html" \
            --json "$QC_DIR/trimmed/${sample}.fastp.json"
    fi

    if [[ ! -s "$bam" ]]; then
        bwa mem -t 8 \
            -R "@RG\tID:${sample}\tSM:${sample}\tPL:ILLUMINA" \
            "$REF_FASTA" "$t1" "$t2" |
            samtools sort -@ 4 -m 4G -o "$bam" -
    fi

    samtools index -@ 4 "$bam"
    samtools flagstat -@ 4 "$bam" > "$ALIGN_DIR/${sample}.flagstat.txt"
    samtools stats -@ 4 "$bam" > "$ALIGN_DIR/${sample}.stats.txt"
done

fastqc --threads 8 --outdir "$QC_DIR/trimmed" "$TRIM_DIR"/*.fastq.gz

BAMS=(
    "$ALIGN_DIR/yMCa.sorted.bam"
    "$ALIGN_DIR/yMCb.sorted.bam"
    "$ALIGN_DIR/yMCc.sorted.bam"
    "$ALIGN_DIR/yeCa.sorted.bam"
    "$ALIGN_DIR/yeCb.sorted.bam"
    "$ALIGN_DIR/yeCc.sorted.bam"
)

bcftools mpileup \
    --threads 8 \
    -Ou \
    -f "$REF_FASTA" \
    -q 20 -Q 20 \
    -a FORMAT/DP,FORMAT/AD \
    "${BAMS[@]}" |
    bcftools call \
        --threads 8 \
        --ploidy 1 \
        -mv \
        -Ob \
        -o "$VAR_DIR/cohort.raw.bcf"

bcftools index -f "$VAR_DIR/cohort.raw.bcf"

bcftools norm \
    -f "$REF_FASTA" \
    -m -any \
    -Ou "$VAR_DIR/cohort.raw.bcf" |
    bcftools filter \
        -s LowQual \
        -e 'QUAL<30' \
        -Oz \
        -o "$VAR_DIR/cohort.filtered.vcf.gz"

bcftools index -f -t "$VAR_DIR/cohort.filtered.vcf.gz"
bcftools stats "$VAR_DIR/cohort.filtered.vcf.gz" > "$VAR_DIR/cohort.filtered.stats.txt"

bcftools query \
    -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL[\t%SAMPLE=%GT:%DP:%AD]\n' \
    "$VAR_DIR/cohort.filtered.vcf.gz" \
    > "$VAR_DIR/cohort.filtered.genotypes.tsv"

multiqc --force --outdir "$QC_DIR/multiqc" "$QC_DIR" "$ALIGN_DIR" "$VAR_DIR"

touch "$ROOT/PIPELINE_COMPLETE"
echo "Figure 2b first-pass pipeline completed at $(date -Is)"
