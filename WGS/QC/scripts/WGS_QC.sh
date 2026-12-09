#!/bin/bash
#SBATCH --job-name=WGS_QC
#SBATCH --partition=msc_appbio
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --output=qc/WGS/logs/WGS_QC_%j.log

set -euo pipefail

# Project directory
cd "${SLURM_SUBMIT_DIR:-$PWD}"

# Load QC software
module load fastqc/0.12.1
module load py-multiqc/1.28

# Record software versions
echo "WGS QC started"
date
fastqc --version
multiqc --version

# Create output directories
mkdir -p qc/WGS/{fastqc,multiqc}

# Specify the 12 expected input files
files=(rawdata/WGS/SRR113182{47..52}_{1,2}.fastq.gz)

# Check input files
for file in "${files[@]}"; do
    if [[ ! -s "$file" ]]; then
        echo "ERROR: Missing or empty file: $file"
        exit 1
    fi
done

# Step 1: Assess raw sequencing quality
fastqc \
    --threads "$SLURM_CPUS_PER_TASK" \
    --outdir qc/WGS/fastqc \
    "${files[@]}"

# Step 2: Aggregate FastQC reports
multiqc qc/WGS/fastqc \
    --outdir qc/WGS/multiqc

echo "WGS QC completed"
date
