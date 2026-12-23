#!/bin/bash
#SBATCH --job-name=RNAseq_validation
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/validation_%j.out
#SBATCH --error=logs/validation_%j.err

set -euo pipefail

module load star/2.7.11b

PROJECT=/scratch/grp/msc_appbio/methanol_assimilation
VALIDATION=/scratch/users/k26136104/group_project_1002/RNAseq_validation

INDEX="$PROJECT/reference/S288C/STAR_index"
INPUT="$PROJECT/results/RNAseq/trimmed"
OUTPUT="$VALIDATION/STAR"

mkdir -p "$OUTPUT"

STAR --version

# Independently align all four RNA-seq samples.
for SAMPLE in SRR11318268 SRR11318269 SRR11318270 SRR11318271
do
    echo "Starting validation: $SAMPLE"

    STAR \
        --runThreadN 6 \
        --genomeDir "$INDEX" \
        --readFilesIn \
            "$INPUT/${SAMPLE}_1.trimmed.fastq.gz" \
            "$INPUT/${SAMPLE}_2.trimmed.fastq.gz" \
        --readFilesCommand zcat \
        --outFileNamePrefix "$OUTPUT/${SAMPLE}_" \
        --outSAMtype None \
        --outFilterMultimapNmax 20 \
        --quantMode GeneCounts

    echo "Completed validation: $SAMPLE"
done

echo "All RNA-seq validation alignments completed."
