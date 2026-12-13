#!/bin/bash -l
#SBATCH --job-name=WGS_QC_verify
#SBATCH --partition=cpu
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --output=logs/WGS_QC_verify_%j.log

set -eo pipefail
shopt -s nullglob

# Project directory
: "${SLURM_JOB_ID:?Submit this script with sbatch from the HPC project directory.}"
cd "${SLURM_SUBMIT_DIR:?}"

# Match the group run when its software modules are available.
if ! command -v module >/dev/null 2>&1 || ! module load fastqc/0.12.1 py-multiqc/1.28; then
    export PATH="$PWD/envs/fig2b_mamba/bin:$PATH"
fi
set -u

# Record software versions
echo "WGS QC started"
date
fastqc --version
multiqc --version

# Keep independent QC results in a new directory for each Slurm job.
output="qc/WGS_verify/$SLURM_JOB_ID"
mkdir -p "$output/fastqc" "$output/multiqc"

# Specify and check the 12 expected raw FASTQ files.
files=(raw/wgs/SRR113182{47..52}_{1,2}.fastq.gz)
for file in "${files[@]}"; do
    if [[ ! -r "$file" || ! -s "$file" ]]; then
        printf 'Missing, empty, or unreadable FASTQ: %s\n' "$file" >&2
        exit 1
    fi
done

# Step 1: Assess raw sequencing quality.
fastqc \
    --threads "$SLURM_CPUS_PER_TASK" \
    --outdir "$output/fastqc" \
    "${files[@]}"

reports=("$output/fastqc/"*_fastqc.zip)
if (( ${#reports[@]} != ${#files[@]} )); then
    printf 'Expected %s FastQC ZIP reports, found %s.\n' "${#files[@]}" "${#reports[@]}" >&2
    exit 1
fi

# Step 2: Aggregate FastQC reports.
multiqc "$output/fastqc" \
    --outdir "$output/multiqc"
test -s "$output/multiqc/multiqc_report.html"
printf 'MultiQC report: %s/%s/multiqc/multiqc_report.html\n' "$PWD" "$output"
echo "WGS QC completed"
date
