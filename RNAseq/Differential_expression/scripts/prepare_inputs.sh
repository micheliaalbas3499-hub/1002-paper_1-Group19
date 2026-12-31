#!/usr/bin/env bash
#SBATCH --job-name=fig4_inputs
#SBATCH --partition=cpu
#SBATCH --time=04:00:00
#SBATCH --mem=2G
#SBATCH --cpus-per-task=1
#SBATCH --output=prepare_%j.log
set -euo pipefail

cd "${SLURM_SUBMIT_DIR:-$PWD}"
raw="${RNA_FASTQ_DIR:-$PWD/raw}"
mkdir -p "$raw" reference

download() {
    local url=$1 path=$2
    if [[ ! -s "$path" ]]; then
        curl -fL --retry 3 -C - -o "$path.part" "$url"
        mv "$path.part" "$path"
    fi
}

# ENA reports the paired files in a semicolon-delimited field.
while IFS=$'\t' read -r run files checksums; do
    [[ "$run" == run_accession ]] && continue
    IFS=';' read -r -a pairs <<< "$files"
    for path in "${pairs[@]}"; do
        download "https://$path" "$raw/${path##*/}"
    done
done < <(tr -d '\r' < input/ena_runs.tsv)
manifest="$PWD/input/fastq.md5"
(cd "$raw" && md5sum -c "$manifest")

base=https://ftp.ensemblgenomes.ebi.ac.uk/pub/fungi/release-63
species=saccharomyces_cerevisiae
stem=Saccharomyces_cerevisiae.R64-1-1
download "$base/fasta/$species/dna/$stem.dna.toplevel.fa.gz" reference/S288C.fa.gz
download "$base/gtf/$species/$stem.63.gtf.gz" reference/S288C.gtf.gz
for file in reference/S288C.fa reference/S288C.gtf; do
    gzip -t "$file.gz"
    gzip -dc "$file.gz" > "$file.part"
    mv "$file.part" "$file"
done

