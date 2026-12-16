# Figure 2b — WGS alignment and variant calling

YI (B) independently reran the raw-read QC and led alignment and variant calling. This guide covers the two workflows, their run records, and the files for handoff.

## Where to find the data, scripts, and results

The folder paths in the tables are relative to `WGS/AQ/`. Run the shell commands from the repository root, where the `WGS/` directory is visible.

### Method 1 files — BWA-MEM and bcftools

| Folder | What it contains |
| --- | --- |
| `method1/data/` | [ENA download URLs](method1/data/wgs_fastq_urls.txt) and [MD5 checksums](method1/data/wgs_fastq_md5.txt) for the 12 FASTQs. The [archived cohort variant CSV](method1/data/YGR067C_variants.csv) records the `YGR067C` calls, genotypes, and depths for all six samples. |
| `method1/scripts/` | The [Slurm pipeline](method1/scripts/fig2b_pipeline.sh) runs read QC, trimming, alignment, and variant calling. The [CSV export script](method1/scripts/export_ygr067c_csv.sh) extracts the `YGR067C` calls. The [length-check script](method1/scripts/figure2b_predict_lengths.sh) uses that export and the indexed reference. |
| `method1/results/` | [Archived protein-length CSV](method1/results/predicted_lengths.csv) for the reference and all six samples. This is the comparison table for a fresh run. |

The download manifests and archived cohort CSV now live under `method1/data/`, and the three Method 1 scripts live under `method1/scripts/`. On CREATE HPC, the pipeline still reads FASTQs from the run's `raw/wgs/` directory and writes BAMs, VCFs, and fresh CSVs to `alignment/`, `variants/`, and `results/fig2b/`.

### Method 2 files — Geneious Prime

| Folder | What it contains |
| --- | --- |
| `method2/Geneious/data/` | Local copies of the untrimmed ENA paired-end FASTQs for `yMCa`, `yMCb`, and `yMCc`. Both methods use the same [download URLs](method1/data/wgs_fastq_urls.txt) and [MD5 checksums](method1/data/wgs_fastq_md5.txt). |
| `method2/Geneious/reference/` | The repository includes the CEN.PK 113-7D [GenBank file](method2/Geneious/reference/GCA_000269885.1_ASM26988v1_genomic.gbff) for Geneious import and the matching [FASTA file](method2/Geneious/reference/GCA_000269885.1_ASM26988v1_genomic.fna) for the length check. [Step 2.3](#23-prepare-and-import-the-cenpk-113-7d-reference) gives the import steps and backup NCBI links. |
| `method2/Geneious/scripts/` | The [length-check script](method2/Geneious/scripts/predict_geneious_lengths.py) reads the reference FASTA and the three exported variant CSVs. Alignment and variant calling are performed in the Geneious desktop application. |
| `method2/Geneious/results/` | Three HTML assembly reports (one per evolved sample), three chromosome VII variant exports named `<sample>_Geneious_variants.csv`, and the [archived protein-length CSV](method2/Geneious/results/predicted_lengths_geneious.csv) for the reference and three evolved samples. |

Download the raw FASTQs from ENA into the local `method2/Geneious/data/` working directory. A clone of this repository provides the two reference files, the Python script, and the seven archived files in `method2/Geneious/results/`.

## Method 1 — BWA-MEM, BAM files, and bcftools on CREATE HPC

Run the commands from the repository root on CREATE HPC. Use a fresh working copy for an independent rerun: the pipeline reuses existing trimmed reads and BAMs. The same checksum-verified raw FASTQs can be shared between group members.

1. **Prepare the raw reads.** Place the 12 paired-end FASTQs from [ENA BioProject PRJNA612934](https://www.ebi.ac.uk/ena/browser/view/PRJNA612934) in `raw/wgs/`. The [download URLs](method1/data/wgs_fastq_urls.txt) and [MD5 checksums](method1/data/wgs_fastq_md5.txt) cover runs `SRR11318247`–`SRR11318252`. Submit the transfer job below, then check that it reaches `COMPLETED` with exit code `0:0` before starting the alignment job. If you already have the files, use the checksum command below. The pipeline requires `DOWNLOAD_COMPLETE`, which is created only when the checks succeed.

   ```bash
   mkdir -p raw/wgs logs

   download_job=$(sbatch --parsable --partition=cpu --time=06:00:00 --cpus-per-task=4 --mem=2G \
     --job-name=fig2b_download --output=logs/%x_%j.out \
     --wrap='set -eu
   xargs -r -n1 -P4 wget -c -P raw/wgs < WGS/AQ/method1/data/wgs_fastq_urls.txt
   cd raw/wgs
   md5sum -c ../../WGS/AQ/method1/data/wgs_fastq_md5.txt
   touch DOWNLOAD_COMPLETE')
   sacct -j "$download_job" --format=JobID,State,ExitCode
   ```

   To check FASTQs copied from shared storage instead:

   ```bash
   (cd raw/wgs && md5sum -c ../../WGS/AQ/method1/data/wgs_fastq_md5.txt && touch DOWNLOAD_COMPLETE)
   ```

2. **Create the software environment.** From the repository root, use one of the following commands to install the pinned tools under `envs/fig2b_mamba`. The pipeline, variant export, and length check use this prefix. If `micromamba` is available, use:

   ```bash
   micromamba create -y -p "$PWD/envs/fig2b_mamba" \
     -c conda-forge -c bioconda --strict-channel-priority \
     fastqc=0.12.1 fastp=0.23.4 bwa=0.7.18 \
     samtools=1.20 bcftools=1.20 multiqc=1.25.1
   ```

   On CREATE, if `micromamba` is unavailable, load the documented Miniforge module and use its Conda command with the same package versions and prefix. [CREATE virtual environments guide](https://docs.er.kcl.ac.uk/CREATE/tools/virtual_environments/#mamba)

   ```bash
   module load miniforge3/26.1.1-3 &&
   CONDA_PKGS_DIRS="$PWD/envs/.conda-pkgs" CONDA_OVERRIDE_ARCHSPEC=x86_64_v3 \
   conda create -y -p "$PWD/envs/fig2b_mamba" \
     --override-channels -c conda-forge -c bioconda --strict-channel-priority \
     fastqc=0.12.1 fastp=0.23.4 bwa=0.7.18 \
     samtools=1.20 bcftools=1.20 multiqc=1.25.1
   ```

3. **Run alignment and variant calling.** After the FASTQ check succeeds, submit [the Slurm pipeline](method1/scripts/fig2b_pipeline.sh). It downloads and indexes the reference, runs read QC and fastp, creates the six sorted BAMs and alignment statistics in `alignment/`, then writes the indexed cohort VCF in `variants/`.

   ```bash
   mkdir -p logs
   job_id=$(sbatch --parsable WGS/AQ/method1/scripts/fig2b_pipeline.sh)
   sacct -j "$job_id" --format=JobID,State,ExitCode
   ```

4. **Check the outputs and export the variant table.** Once the job shows `COMPLETED` with exit code `0:0`, run the following from the same directory. Compare the six alignment rates and the exported CSV with the run record below and the [group's YGR067C comparison CSV](method1/data/YGR067C_variants.csv).

   ```bash
   ./envs/fig2b_mamba/bin/samtools quickcheck -v alignment/*.sorted.bam
   awk '/ primary mapped / {print FILENAME, $0}' alignment/*.flagstat.txt
   ./envs/fig2b_mamba/bin/bcftools query -l variants/cohort.filtered.vcf.gz
   bash WGS/AQ/method1/scripts/export_ygr067c_csv.sh
   ```

   The export is written to `results/fig2b/YGR067C_variants.csv`. Compare the genomic coordinates, REF/ALT, and each sample's genotype (`GT`), depth (`DP`), and allele depths (`AD`).

5. **Check the length result behind the 159-aa comparison.** Once the FASTA index and regional CSV are available, run the [length-check script](method1/scripts/figure2b_predict_lengths.sh) from the repository root. It writes a fresh CSV under `results/fig2b/`. Compare it with the [archived Method 1 result](method1/results/predicted_lengths.csv).

   ```bash
   bash WGS/AQ/method1/scripts/figure2b_predict_lengths.sh &&
   diff -u WGS/AQ/method1/results/predicted_lengths.csv results/fig2b/predicted_lengths.csv
   ```

   The reference row has a predicted length of 804 aa. The B row has a first stop at codon 646 and a predicted length of 645 aa, a difference of 159 aa.

To rerun the independent raw-read QC check by itself, submit `sbatch WGS/QC/scripts/WGS_QC_verify.sh` from the same repository root after preparing the FASTQs and the `logs/` directory. Compare `qc/WGS_verify/<job_id>/multiqc/multiqc_report.html` with the primary QC report linked below. The script uses the FastQC 0.12.1 and MultiQC 1.28 modules when available and records the versions it actually uses in the job log.

## Where the download manifests came from

The URL and MD5 manifests in `WGS/AQ/method1/data/` were generated from the ENA run report for `PRJNA612934`. For each paired-end run, ENA provides two semicolon-separated entries in `fastq_ftp` and two matching values in `fastq_md5`. The URLs use the HTTPS form of the ENA paths. The expected MD5 values come from ENA. [ENA run report](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA612934&result=read_run&fields=run_accession,library_strategy,library_layout,fastq_ftp,fastq_md5&format=tsv)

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

  diff -u <(sort metadata/wgs_fastq_urls.txt) <(sort WGS/AQ/method1/data/wgs_fastq_urls.txt)
  diff -u <(sort metadata/wgs_fastq_md5.txt) <(sort WGS/AQ/method1/data/wgs_fastq_md5.txt)
)
```

Both `diff` commands produce no output when the regenerated entries match, regardless of ENA's row order.

## Run record — YI (B)

- **Reference and method.** CEN.PK113-7D, GenBank assembly [`GCA_000269885.1` (ASM26988v1)](https://www.ncbi.nlm.nih.gov/bioproject/52955). The `YGR067C` region is `CM001528.1:622090–624504` on the reverse strand. Our pipeline used fastp-trimmed reads, BWA-MEM and haploid calling with bcftools. It applied minimum mapping and base qualities of 20 and labelled records with `QUAL < 30` as `LowQual`. The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7643182/) used untrimmed reads and Geneious.
- **Software.** WGS pipeline environment: FastQC 0.12.1, fastp 0.23.4, BWA 0.7.18, samtools 1.20, bcftools 1.20, and MultiQC 1.25.1. Independent raw-read QC used FastQC 0.12.1 and MultiQC 1.28, matching the primary QC report.
- **Alignment and variants.** Slurm job `38911057` completed with exit code `0:0`. All six sorted BAMs passed `samtools quickcheck`, and the cohort VCF contained all six sample names. The region export contained four PASS calls. The cohort CSV records the genotype, read depth, and allele depths for all six samples.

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

## Method 2 — Geneious Prime with untrimmed reads

This rerun starts with the same ENA paired-end FASTQs as Method 1 and maps them directly in Geneious Prime. The paper used Geneious Pro to map untrimmed reads to CEN.PK 113-7D and reported over 99% mapped reads per sample at approximately 100× coverage. The authors specify Geneious Pro version 11 for transferring CDS annotations from S288C to CEN.PK 113-7D. Our group did not have a compatible licence for that legacy version. We used **Geneious Prime 2027.0.2** under a **30-day trial** and used the public GenBank annotation of CEN.PK 113-7D for this rerun. [Paper Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7643182/)

### 2.1 Download, install, and activate Geneious Prime

Geneious Prime is commercial software with paid subscription plans. The vendor offers a 30-day free trial to eligible users. Our group used the trial to access the current Geneious mapper. [Official pricing](https://www.geneious.com/pricing) · [Official trial FAQ](https://help.geneious.com/hc/en-us/articles/360045072511-Can-I-get-a-free-trial)

1. Open the official download page and choose the installer for your operating system. On Windows, download the Windows 64-bit installer, open it, finish the setup, and launch Geneious Prime. This guide uses the Windows interface. [Official Geneious download](https://www.geneious.com/download) · [Version 2027.0 release page](https://www.geneious.com/updates/geneious-prime-2027-0)
2. On the official free-trial page, enter your email and click **Get Started** to apply for the 30-day trial. Check your inbox and spam folder for the reply. If the site says **We're reviewing your request**, wait for its reply before resubmitting. [Official 30-day trial application](https://www.geneious.com/free-trial)
3. In Geneious Prime, open **Help → Activate a License → Email Sign In**. Use the email associated with the trial and follow the sign-in prompts. If you see **No Licenses Found**, check the account email and whether the trial request has been approved. Open **Help → About Geneious Prime** to record the exact version. [Official activation guide](https://help.geneious.com/hc/en-us/articles/360044629352-How-to-activate-a-Geneious-Prime-license-Where-is-my-License-Key)

### 2.2 Download the paired-end WGS reads from ENA

The six WGS runs are listed under **PRJNA612934** in ENA. The accession **PRJNA612896** cited in the paper resolves to its RNA-seq runs. In the table below, the run link opens the ENA run page and the two FASTQ links download the exact mates for that sample. [ENA WGS project](https://www.ebi.ac.uk/ena/browser/view/PRJNA612934) · [ENA RNA-seq project](https://www.ebi.ac.uk/ena/browser/view/PRJNA612896) · [ENA WGS file report](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA612934&result=read_run&fields=run_accession,sample_alias,library_strategy,library_layout,fastq_ftp,fastq_md5&format=tsv)

| Sample | Condition | ENA run | Mate 1 | Mate 2 |
| --- | --- | --- | --- | --- |
| yMCa | Methanol + yeast extract | [SRR11318249](https://www.ebi.ac.uk/ena/browser/view/SRR11318249) | [FASTQ 1](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/049/SRR11318249/SRR11318249_1.fastq.gz) | [FASTQ 2](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/049/SRR11318249/SRR11318249_2.fastq.gz) |
| yMCb | Methanol + yeast extract | [SRR11318248](https://www.ebi.ac.uk/ena/browser/view/SRR11318248) | [FASTQ 1](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/048/SRR11318248/SRR11318248_1.fastq.gz) | [FASTQ 2](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/048/SRR11318248/SRR11318248_2.fastq.gz) |
| yMCc | Methanol + yeast extract | [SRR11318247](https://www.ebi.ac.uk/ena/browser/view/SRR11318247) | [FASTQ 1](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/047/SRR11318247/SRR11318247_1.fastq.gz) | [FASTQ 2](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/047/SRR11318247/SRR11318247_2.fastq.gz) |
| yeCa | Yeast extract only | [SRR11318252](https://www.ebi.ac.uk/ena/browser/view/SRR11318252) | [FASTQ 1](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/052/SRR11318252/SRR11318252_1.fastq.gz) | [FASTQ 2](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/052/SRR11318252/SRR11318252_2.fastq.gz) |
| yeCb | Yeast extract only | [SRR11318251](https://www.ebi.ac.uk/ena/browser/view/SRR11318251) | [FASTQ 1](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/051/SRR11318251/SRR11318251_1.fastq.gz) | [FASTQ 2](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/051/SRR11318251/SRR11318251_2.fastq.gz) |
| yeCc | Yeast extract only | [SRR11318250](https://www.ebi.ac.uk/ena/browser/view/SRR11318250) | [FASTQ 1](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/050/SRR11318250/SRR11318250_1.fastq.gz) | [FASTQ 2](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR113/050/SRR11318250/SRR11318250_2.fastq.gz) |

**Browser download.** Open a run page and download both files under **Generated FASTQ files**, or use the direct mate links above. Save all files together in `WGS/AQ/method2/Geneious/data/`. Keep the `.fastq.gz` extension. Three evolved samples use six FASTQ files, and the workflow including the three controls uses 12. If you already have checksum-verified copies from Method 1, copy the files from its `raw/wgs/` directory to this local folder. Both methods start with the same archive-generated FASTQs from ENA.

**Optional batch download and verification in local Ubuntu/WSL.** YI's six FASTQ files for the three evolved samples were downloaded in Windows PowerShell and checked against ENA's MD5 values. The Bash block below uses the same URLs and checksums. Open Ubuntu/WSL and change to the cloned repository root on a drive visible to Windows. The example uses the current `WGS/AQ/method2/Geneious/data/` layout. Set `fastq_dir` to another Windows-accessible directory if you keep the reads outside the checkout. The block resumes `.part` files and verifies all 12 files, including the three controls. Use the same destination if you already downloaded the files in a browser.

```bash
metadata="$PWD/WGS/AQ/method1/data"
fastq_dir="$PWD/WGS/AQ/method2/Geneious/data"

(
  set -euo pipefail
  mkdir -p "$fastq_dir"
  cd "$fastq_dir"

  while IFS= read -r url; do
    name=${url##*/}
    if [[ ! -f "$name" ]]; then
      curl -fL --retry 2 -C - -o "$name.part" "$url"
      mv -- "$name.part" "$name"
    fi
  done < <(tr -d '\r' < "$metadata/wgs_fastq_urls.txt")

  tr -d '\r' < "$metadata/wgs_fastq_md5.txt" | md5sum -c -
)
```

Every FASTQ should return `OK`. Import only completed `.fastq.gz` files that pass the check. If a finished file fails MD5, move that file aside and run the block again. Method 2 uses the checksum-verified ENA downloads directly, with the mapper's **Do not trim** setting. FastQC can be used to inspect the downloads before import. For example, the original B-strain FASTQs already contained reads of 35–151 bp in the group's FastQC report. [URL manifest](method1/data/wgs_fastq_urls.txt) · [MD5 manifest](method1/data/wgs_fastq_md5.txt) · [ENA generated FASTQ documentation](https://ena-docs.readthedocs.io/en/latest/retrieval/file-download/archive-generated-files.html) · [B-strain FastQC report](../QC/results/fastqc/SRR11318248_1_fastqc.html)

### 2.3 Prepare and import the CEN.PK 113-7D reference

1. Use the checked-in files in `WGS/AQ/method2/Geneious/reference/` for **CEN.PK 113-7D assembly GCA_000269885.1 (ASM26988v1)**. Import the GenBank file into Geneious and use the matching FASTA for step 2.8. Both repository files are already decompressed. [Repository GenBank](method2/Geneious/reference/GCA_000269885.1_ASM26988v1_genomic.gbff) · [Repository FASTA](method2/Geneious/reference/GCA_000269885.1_ASM26988v1_genomic.fna) · [NCBI assembly record](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000269885.1/)

   If you need to obtain either file from NCBI, download the corresponding archive and decompress it into the same directory. [NCBI GenBank download](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/269/885/GCA_000269885.1_ASM26988v1/GCA_000269885.1_ASM26988v1_genomic.gbff.gz) · [NCBI FASTA download](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/269/885/GCA_000269885.1_ASM26988v1/GCA_000269885.1_ASM26988v1_genomic.fna.gz)
2. In Geneious, select **Local** and create a folder for the reference. YI stored it in `Fig2b_yMCb`. With that folder selected, open **File → Import → Files…** or press **Ctrl+I** and select the decompressed `.gbff` file. If prompted, select **GenBank** as the format and confirm the import destination.
3. In **Grouping Sequences**, click **Create list**. Check that the new reference document lists **70 sequences**. Use that entire list for every alignment. Chromosome VII is displayed as `CM001528` in Geneious and as `CM001528.1` in the FASTA. `YGR067C` is annotated as `CENPK1137D_3033` on the reverse strand, at `622090–624504` in 1-based coordinates. [Geneious import manual](https://manual.geneious.com/en/latest/ImportExport.html)

### 2.4 Import and pair the reads for each sample

1. Under **Local**, create a working folder for one sample, for example `Fig2b_yMCa`. Open **File → Import → Files…**, go to `WGS/AQ/method2/Geneious/data/` or your chosen local FASTQ directory, then hold **Ctrl** and select both mates for that sample. The A-strain files are `SRR11318249_1.fastq.gz` and `SRR11318249_2.fastq.gz`.
2. In **FASTQ Sequences Import**, set **Read Technology** to **Illumina**. Select **Pair → Paired End (inward pointing) → pairs of files**. Use **500 bp** as the expected insert size to match our import setting. Keep the files compressed for import. Leave **Generate QC Report for each sequence list after import** clear if you are using the existing FastQC reports.
3. Click **OK** and wait for a single document named with the run accession and described as paired reads. If the files appear as two separate lists, select both in the document table and use **Sequence → Set Paired Reads** with the same orientation and expected insert size. Repeat for each run in its own work folder. [Geneious read-pairing tutorial](https://www.geneious.com/tutorials/map-to-reference)

### 2.5 Map to the whole reference and save the alignment report

1. Select the paired read list for the sample. Open **Align/Assemble → Map to Reference…**. In **Reference Sequence**, click **Choose…**, navigate to the reference folder under **Local**, and select the full `GCA_000269885.1_ASM26988v1…` list.
2. Set **Mapper** to **Geneious** and **Trim** to **Do not trim** to map the original ENA reads. Use the same sensitivity and advanced options across samples. The archived assembly reports confirm five fine-tuning iterations. The sensitivity used in YI's original run remains unverified from those reports. For a fresh run, **Medium Sensitivity/Fast** and **Iterate up to 5 times** are starting settings from the official Geneious tutorial. Record the settings actually used in the rerun. [Geneious mapping tutorial](https://www.geneious.com/tutorials/map-to-reference)
3. Under **Results**, tick **Save contigs** and **Save assembly report**. Click **OK** and wait for the contigs and report to appear.
4. Select the report document and open its **Assembly Report** tab. Record the total reads, mapped reads, and the number of contigs. The percentage is `100 × mapped reads / total reads`. In **Show Options**, verify the trim setting and capture the mapper, sensitivity, fine-tuning, and any changed advanced options. The archived HTML reports omit the trim and sensitivity settings.
5. With the report document selected, click **Export → Export Documents…**. Select **Text (HTML)** and proceed if warned about metadata. Save as `<sample>_Geneious_assembly_report.html` in `WGS/AQ/method2/Geneious/results/`. [Geneious mapping manual](https://manual.geneious.com/en/latest/AssemblyMapping.html#map-to-reference) · [Geneious export manual](https://manual.geneious.com/en/latest/ImportExport.html#exporting-files)

### 2.6 Find and export chromosome VII variants

1. In the sample's document table, filter for `CM001528`. Select the contig named `<run> assembled to … CM001528`. Open **Annotate & Predict → Find Variations/SNPs…**.
2. Apply the following variant-calling thresholds. Choose CDS-only search and include indels.

   | Field | Setting |
   | --- | --- |
   | Minimum coverage | `10` |
   | Minimum variant frequency | `0.90` |
   | Maximum variant p-value | `10^-5` |
   | Minimum strand-bias p-value | `10^-5` when bias exceeds `65%` |
   | Find variants | Inside CDS |

3. Click **OK** and open the contig's **Annotations** tab when the run is complete. In **Type**, select **Polymorphism**. Use **Columns** to show `Minimum`, `Maximum`, `CDS Position`, `Change`, `Coverage`, `Polymorphism Type`, `Variant Frequency`, and the available p-value fields.
4. Clear the coordinate search before clicking **Export table** to include the chromosome VII polymorphism calls. Save each export as `<sample>_Geneious_variants.csv` in `WGS/AQ/method2/Geneious/results/`. The archived B file, `yMCb_Geneious_variants.csv`, is identical to the export named `yMCb_Geneious_polymorphisms.csv` used in the HPC check. [Geneious variant calling manual](https://manual.geneious.com/en/latest/Analyses.html#find-variations-snps) · [Geneious annotation table](https://manual.geneious.com/en/latest/Annotations.html#the-annotations-table)

### 2.7 Run record — YI (B)

| Sample | Total reads | Mapped reads | Geneious mapped fraction | Example `YGR067C` call in export |
| --- | ---: | ---: | ---: | --- |
| yMCa | 13,653,230 | 12,953,445 | 94.87% | `623717 G>C` at 114× coverage and 100% variant frequency |
| yMCb | 11,655,190 | 10,943,563 | 93.89% | `622628 -T` at 114× coverage and 100% variant frequency |
| yMCc | 18,172,700 | 17,243,938 | 94.89% | `623329 G>C` at 163× coverage and 99.4% variant frequency |

Each alignment produced 70 contigs and ran five fine-tuning iterations. The Geneious run record covers the three methanol-evolved samples. The Geneious control runs and genome-wide mean coverage are pending. Method 1 covers all six samples.

### 2.8 Regenerate the Geneious protein-length CSV

Run this command from the repository root in Ubuntu/WSL. For a quick check, use the three variant CSVs and the matching FASTA already in the clone. For a fresh run, save your own variant CSVs in the results folder first. Python 3 is sufficient for this calculation. The same command works on CREATE with the same directory layout. To reuse the FASTA from Method 1 on CREATE, set the `--reference` value to `reference/GCA_000269885.1_ASM26988v1_genomic.fna`.

```bash
geneious_dir="$PWD/WGS/AQ/method2/Geneious"
python3 "$geneious_dir/scripts/predict_geneious_lengths.py" \
  --reference "$geneious_dir/reference/GCA_000269885.1_ASM26988v1_genomic.fna" \
  --results-dir "$geneious_dir/results" &&
cat "$geneious_dir/results/predicted_lengths_geneious.csv"
```

The script writes the CSV in `WGS/AQ/method2/Geneious/results/` alongside its inputs. The B row is `yMCb,646,645,159,20`, recording the stop codon, protein length, shortening, and frameshift tail length.

## Reproduce and compare both methods

### Shared input data

Both methods start with the **same ENA-generated FASTQs**, downloaded from **BioProject PRJNA612934** through the same [URL manifest](method1/data/wgs_fastq_urls.txt) and verified against the same [MD5 manifest](method1/data/wgs_fastq_md5.txt). Method 1 expects the files in `raw/wgs/` on CREATE HPC. Method 2 opens the same `.fastq.gz` files from `WGS/AQ/method2/Geneious/data/` or another local directory accessible to Geneious. Use the checksum-verified original FASTQs for Geneious. The `trimmed/` directory is produced and used by Method 1. [ENA project and run file report](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA612934&result=read_run&fields=run_accession,sample_alias,library_layout,fastq_ftp,fastq_md5&format=tsv)

Both methods use the same CEN.PK 113-7D assembly release `GCA_000269885.1` and assess the reverse-strand `YGR067C` CDS at `CM001528.1:622090–624504`. Method 1 indexes NCBI's genomic FASTA and retrieves its GFF annotation. Method 2 imports the matching annotated GenBank file. [NCBI assembly record](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000269885.1/)

### Step-by-step checklist for a teammate

1. **Get the repository.** Clone the group repository on CREATE HPC for Method 1. If using the Method 2 batch-download commands, also have a copy of the repository on the computer where you run Ubuntu/WSL. Run the download commands from the repository root, where the `WGS` directory is visible. [Group repository](https://github.com/micheliaalbas3499-hub/1002-paper_1-Group19)
2. **Collect the FASTQ pairs and check the files.** Use the links in [step 2.2](#22-download-the-paired-end-wgs-reads-from-ena) or the transfer command in Method 1. Download the two mates for each selected run. Use six files for the three evolved samples or 12 files for the complete six-sample comparison. Check each file against the corresponding MD5 before opening it or submitting an analysis job.
3. **Run Method 1 on CREATE HPC.** Put the 12 verified FASTQs in `raw/wgs/`, create `logs/`, and follow the Method 1 transfer or verification step to produce `raw/wgs/DOWNLOAD_COMPLETE`. Build the listed software environment. Submit `WGS/AQ/method1/scripts/fig2b_pipeline.sh` with `sbatch` from the repository root, then use `sacct` to check the job's state and exit code. After completion, collect the six sorted BAMs and mapping statistics from `alignment/` and the indexed cohort VCF from `variants/`. Run `bash WGS/AQ/method1/scripts/export_ygr067c_csv.sh` and check `results/fig2b/YGR067C_variants.csv` against the archived comparison table. Use step 5 to reproduce the 159-aa comparison from that regional CSV and the indexed reference. [Pipeline script](method1/scripts/fig2b_pipeline.sh) · [CSV export script](method1/scripts/export_ygr067c_csv.sh) · [Committed variant table](method1/data/YGR067C_variants.csv)
4. **Run Method 2 in Geneious Prime.** Install and activate the software in [step 2.1](#21-download-install-and-activate-geneious-prime). Follow [steps 2.3–2.6](#23-prepare-and-import-the-cenpk-113-7d-reference) to import the full reference list, map each paired FASTQ run with **Do not trim**, and save the HTML assembly report and chromosome VII polymorphism CSV in `WGS/AQ/method2/Geneious/results/`. Use [step 2.8](#28-regenerate-the-geneious-protein-length-csv) to regenerate the length CSV.
5. **Check the handoff files.** Match the assembly report and the variant CSV to the sample and run accession. For Method 1, confirm that the cohort VCF has all six sample names. For Method 2, confirm that each completed sample has one report and one CSV.

### What matches and what differs

| Stage | Method 1 on CREATE HPC | Method 2 in Geneious Prime |
| --- | --- | --- |
| Data downloaded | The ENA `PRJNA612934` sample pairs and shared MD5 checksums | The same pairs and expected checksums |
| Reads sent to the mapper | Paired reads after `fastp` adapter and quality processing | The downloaded FASTQs imported as paired reads with **Do not trim** |
| Reference | CEN.PK 113-7D `GCA_000269885.1` FASTA plus GFF | The annotated GenBank file for the same assembly |
| Alignment | BWA-MEM, followed by SAMtools sorting, indexing and statistics | Geneious mapper, with contigs and assembly reports saved in the desktop application |
| Variant calling | Cohort haploid `bcftools` calls with MAPQ ≥20, base quality ≥20 and the `LowQual` label for QUAL <30 | Per-sample CDS calls with coverage ≥10, variant frequency ≥0.90, variant p-value ≤10⁻⁵ and the strand-bias threshold from step 2.6 |
| Files to review | Sorted BAMs and indexes, flagstat reports, indexed cohort VCF, and `YGR067C` CSV | HTML assembly reports, contigs, and per-sample polymorphism CSVs |
| Sample coverage of the completed work | Three evolved samples and three controls | Three evolved samples. The three control runs and genome-wide mean coverage are pending. |

### Mapping results side by side

| Sample | Method 1 primary reads mapped | Method 2 assembly-report mapped fraction |
| --- | ---: | ---: |
| yMCa | 95.39% | 94.87% |
| yMCb | 94.53% | 93.89% |
| yMCc | 95.50% | 94.89% |
| yeCa | 97.51% | Pending |
| yeCb | 97.81% | Pending |
| yeCc | 97.29% | Pending |

Method 1 reports the mapped fraction of primary reads from `samtools flagstat` after trimming. Method 2 reports the fraction of the input reads counted as assembled in the Geneious report.

## Discussion — the reported 160-aa shortening in lineage B

Both workflows recovered the same B-lineage deletion, recorded as `622627 AT>A` in the Method 1 VCF and `622628 -T` in the Geneious export. The reconstructed B sequence has an amino acid at position 645 and a stop at codon 646. The predicted protein therefore has **645 aa**, including its 20-aa frameshift tail, versus **804 aa** in the reference. The predicted length difference is **159 aa**. The paper's Figure 2b reports a shortening of **160 aa**. [Published Figure 2b](https://www.nature.com/articles/s41467-020-19390-9.pdf#page=4)

One possible explanation is the starting point of an inclusive count. Positions 646 through 804 account for `804 - 646 + 1 = 159` positions. Starting at 645 would give 160 and include position 645, which is occupied in the B protein. We checked 50 B-lineage reads with matching flanks and base quality of at least Q20 across both codons. All 50 supported `CAT` (histidine) at 645 and `TAA` (stop) at 646. The authors' exact sequence and counting convention for the figure remain unverified.

## Files for handoff

| Workflow | Files to share in the repository |
| --- | --- |
| Shared WGS inputs | [ENA URL manifest](method1/data/wgs_fastq_urls.txt) and [MD5 manifest](method1/data/wgs_fastq_md5.txt). |
| Method 1 | [Slurm pipeline](method1/scripts/fig2b_pipeline.sh), [regional CSV export script](method1/scripts/export_ygr067c_csv.sh), and [cohort YGR067C variant CSV](method1/data/YGR067C_variants.csv). The [length-check script](method1/scripts/figure2b_predict_lengths.sh) and [archived result](method1/results/predicted_lengths.csv) support the 159-aa comparison. Keep the BAMs and indexed cohort VCF on CREATE for the group. |
| Method 2 | Share the three assembly-report HTML files, three variant CSVs, and [protein-length CSV](method2/Geneious/results/predicted_lengths_geneious.csv) from `method2/Geneious/results/`, along with the [length-check script](method2/Geneious/scripts/predict_geneious_lengths.py). |
| Independent raw-read QC | [QC verification script](../QC/scripts/WGS_QC_verify.sh) and [primary MultiQC report](../QC/results/multiqc/multiqc_report.html), under `WGS/QC/`. |
