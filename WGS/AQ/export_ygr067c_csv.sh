#!/usr/bin/env bash
set -euo pipefail

# Run from the HPC project root after the cohort VCF has been generated.
bcftools=./envs/fig2b_mamba/bin/bcftools
vcf=variants/cohort.filtered.vcf.gz
region=CM001528.1:622090-624504
output=results/fig2b/YGR067C_variants.csv

samples=$("$bcftools" query -l "$vcf")
if [[ -z "$samples" ]]; then
    printf 'No samples in %s\n' "$vcf" >&2
    exit 1
fi

# ALT and AD can contain commas, so preserve each one as a quoted CSV field.
rows=$("$bcftools" query -r "$region" \
    -f '%CHROM,%POS,%REF,"%ALT",%FILTER[,%GT,%DP,"%AD"]\n' "$vcf")
if [[ -z "$rows" ]]; then
    printf 'No variants found in %s\n' "$region" >&2
    exit 1
fi

mkdir -p "$(dirname "$output")"
{
    printf 'CHROM,POS,REF,ALT,FILTER'
    while IFS= read -r sample; do
        printf ',"%s_GT","%s_DP","%s_AD"' "$sample" "$sample" "$sample"
    done <<< "$samples"
    printf '\n%s\n' "$rows"
} > "$output"

printf 'CSV saved to %s\n' "$output"
