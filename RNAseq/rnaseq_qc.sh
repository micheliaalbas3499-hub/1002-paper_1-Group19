#!/bin/bash -l

#SBATCH --job-name=RNAseq_QC
#SBATCH --partition=msc_appbio
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=rnaseq_qc_%j.log

set -euo pipefail

# 1. Load quality control software
module load fastqc/0.12.1
module load py-multiqc/1.28

# 2. Define input and output directories
RAW="/scratch/grp/msc_appbio/methanol_assimilation/raw_data/RNAseq/FASTQ"
QC="/scratch/users/$USER/group_project_1002/QC/RNAseq"

# 3. Create directories for QC results
mkdir -p "$QC/FastQC" "$QC/MultiQC"

# 4. Identify raw sequencing files
shopt -s nullglob
FILES=("$RAW"/*.fastq "$RAW"/*.fastq.gz)

# Check that all eight FASTQ files are available
if [ "${#FILES[@]}" -ne 8 ]; then
    echo "ERROR: Expected 8 FASTQ files."
    exit 1
fi

# 5. Run FastQC on raw sequencing reads
fastqc --threads 4 \
    --outdir "$QC/FastQC" \
    "${FILES[@]}"

# 6. Combine FastQC reports using MultiQC
multiqc "$QC/FastQC" \
    --outdir "$QC/MultiQC"

echo "RNA-seq quality control completed!"
