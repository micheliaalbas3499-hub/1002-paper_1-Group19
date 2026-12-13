# Figure 2b — Reproducing the WGS analysis

Run the commands from the repository root on CREATE HPC. Use a fresh working copy for an independent rerun: the pipeline reuses existing trimmed reads and BAMs. The same checksum-verified raw FASTQs can be shared between group members.

1. **Prepare the raw reads.** Place the 12 paired-end FASTQs from [ENA BioProject PRJNA612934](https://www.ebi.ac.uk/ena/browser/view/PRJNA612934) in `raw/wgs/`. The [download URLs](metadata/wgs_fastq_urls.txt) and [MD5 checksums](metadata/wgs_fastq_md5.txt) cover runs `SRR11318247`–`SRR11318252`. To download the reads on a compute node, submit the transfer job below. If you already have the files, run the checksum command instead. The pipeline requires `DOWNLOAD_COMPLETE`, which is created only when the checks succeed.

   ```bash
   mkdir -p raw/wgs logs

   sbatch --partition=cpu --time=06:00:00 --cpus-per-task=4 --mem=2G \
     --job-name=fig2b_download --output=logs/%x_%j.out \
     --wrap='set -eu
   xargs -r -n1 -P4 wget -c -P raw/wgs < WGS/AQ/metadata/wgs_fastq_urls.txt
   cd raw/wgs
   md5sum -c ../../WGS/AQ/metadata/wgs_fastq_md5.txt
   touch DOWNLOAD_COMPLETE'
   ```

   To check FASTQs copied from shared storage instead:

   ```bash
   (cd raw/wgs && md5sum -c ../../WGS/AQ/metadata/wgs_fastq_md5.txt && touch DOWNLOAD_COMPLETE)
   ```

2. **Create the software environment.** With `micromamba` available, install the versions used for the WGS pipeline into the location expected by both scripts.

   ```bash
   micromamba create -y -p "$PWD/envs/fig2b_mamba" \
     -c conda-forge -c bioconda --strict-channel-priority \
     fastqc=0.12.1 fastp=0.23.4 bwa=0.7.18 \
     samtools=1.20 bcftools=1.20 multiqc=1.25.1
   ```

3. **Run alignment and variant calling.** After the FASTQ check succeeds, submit [the Slurm pipeline](fig2b_pipeline.sh). It downloads and indexes the reference, runs read QC and fastp, creates the six sorted BAMs and alignment statistics in `alignment/`, then writes the indexed cohort VCF in `variants/`.

   ```bash
   mkdir -p logs
   job_id=$(sbatch --parsable WGS/AQ/fig2b_pipeline.sh)
   sacct -j "$job_id" --format=JobID,State,ExitCode
   ```

4. **Check the outputs and export the variant table.** Once the job shows `COMPLETED` with exit code `0:0`, run the following from the same directory. Compare the six alignment rates and the exported CSV with the run record below and the [group's YGR067C comparison CSV](YGR067C_variants.csv).

   ```bash
   ./envs/fig2b_mamba/bin/samtools quickcheck -v alignment/*.sorted.bam
   awk '/ primary mapped / {print FILENAME, $0}' alignment/*.flagstat.txt
   ./envs/fig2b_mamba/bin/bcftools query -l variants/cohort.filtered.vcf.gz
   bash WGS/AQ/export_ygr067c_csv.sh
   ```

   The export is written to `results/fig2b/YGR067C_variants.csv`. Compare the genomic coordinates, REF/ALT, and each sample's genotype (`GT`), depth (`DP`), and allele depths (`AD`).

To rerun the independent raw-read QC check by itself, submit `sbatch WGS/QC/scripts/WGS_QC_verify.sh` from the same repository root after preparing the FASTQs and the `logs/` directory. Compare `qc/WGS_verify/<job_id>/multiqc/multiqc_report.html` with the primary QC report linked below. The script uses the FastQC 0.12.1 and MultiQC 1.28 modules when available and records the versions it actually uses in the job log.

## Where the download manifests came from

The URL and MD5 manifests in `WGS/AQ/metadata/` were generated from the ENA run report for `PRJNA612934`. For each paired-end run, ENA provides two semicolon-separated entries in `fastq_ftp` and two matching values in `fastq_md5`. The URLs use the HTTPS form of the ENA paths. The expected MD5 values come from ENA. [ENA run report](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA612934&result=read_run&fields=run_accession,library_strategy,library_layout,fastq_ftp,fastq_md5&format=tsv)

The checked-in manifests are enough to download and verify the FASTQs. To regenerate them from ENA and compare them with the repository copies, run this optional block from the repository root. It saves the regenerated copies in the project's `metadata/` directory.

```bash
(
  set -e
  mkdir -p metadata
  ena_report=metadata/PRJNA612934_ENA.tsv
  curl -fsSL 'https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA612934&result=read_run&fields=run_accession,library_strategy,library_layout,fastq_ftp,fastq_md5&format=tsv' -o "$ena_report"

  awk -F '\t' '
    $1 ~ /^SRR113182(47|48|49|50|51|52)$/ && $2 == "WGS" && $3 == "PAIRED" {
      sub(/\r$/, "")
      if (split($4, urls, ";") != 2 || split($5, md5, ";") != 2) exit 1
      for (i = 1; i <= 2; i++) {
        n = split(urls[i], path, "/")
        print "https://" urls[i] "\t" md5[i] "  " path[n]
      }
    }
  ' "$ena_report" > metadata/wgs_fastq_ena_records.tsv

  test "$(wc -l < metadata/wgs_fastq_ena_records.tsv)" -eq 12
  cut -f1 metadata/wgs_fastq_ena_records.tsv > metadata/wgs_fastq_urls.txt
  cut -f2 metadata/wgs_fastq_ena_records.tsv > metadata/wgs_fastq_md5.txt

  diff -u <(sort metadata/wgs_fastq_urls.txt) <(sort WGS/AQ/metadata/wgs_fastq_urls.txt)
  diff -u <(sort metadata/wgs_fastq_md5.txt) <(sort WGS/AQ/metadata/wgs_fastq_md5.txt)
)
```

Both `diff` commands produce no output when the regenerated entries match, regardless of ENA's row order.

## Run record — YI (B)

- **Reference and method.** CEN.PK113-7D, GenBank assembly [`GCA_000269885.1` (ASM26988v1)](https://www.ncbi.nlm.nih.gov/bioproject/52955). The `YGR067C` region is `CM001528.1:622090–624504` on the reverse strand. Our pipeline used fastp-trimmed reads, BWA-MEM and haploid calling with bcftools. It applied minimum mapping and base qualities of 20 and labelled records with `QUAL < 30` as `LowQual`. The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7643182/) used untrimmed reads and Geneious.
- **Software.** WGS pipeline environment: FastQC 0.12.1, fastp 0.23.4, BWA 0.7.18, samtools 1.20, bcftools 1.20, and MultiQC 1.25.1. Independent raw-read QC used FastQC 0.12.1 and MultiQC 1.28, matching the primary QC report.
- **Alignment and variants.** Slurm job `38911057` completed with exit code `0:0`. All six sorted BAMs passed `samtools quickcheck`, and the cohort VCF contained all six sample names. The region export contained four variants. Three matched the paper's reported truncating variants, one in each methanol-evolved lineage. All three yeast-extract-only controls were called as reference at those three sites.

| Sample | WGS run | Group | Primary reads mapped |
| --- | --- | --- | ---: |
| yMCa | SRR11318249 | Methanol + yeast extract | 95.39% |
| yMCb | SRR11318248 | Methanol + yeast extract | 94.53% |
| yMCc | SRR11318247 | Methanol + yeast extract | 95.50% |
| yeCa | SRR11318252 | Yeast extract only | 97.51% |
| yeCb | SRR11318251 | Yeast extract only | 97.81% |
| yeCc | SRR11318250 | Yeast extract only | 97.29% |

The denominator for each rate is the number of primary reads in that sample, as reported by `samtools flagstat` in `alignment/<sample>.flagstat.txt`.

**Independent raw-read QC (Slurm job `39275794`).** Compared YI's independently generated MultiQC HTML with [Yue's report](../QC/results/multiqc/multiqc_report.html). Both contained the same 12 FASTQ reports. The General Statistics values and all FastQC module status calls agreed across the 12 files. All 12 had 39% GC. For example, `SRR11318248_1` had 5,827,595 reads in both reports. Per Base Sequence Quality and Adapter Content passed for all 12 files. Per Base Sequence Content failed for all 12, and Sequence Length Distribution and Sequence Duplication Levels showed warnings for all 12.
