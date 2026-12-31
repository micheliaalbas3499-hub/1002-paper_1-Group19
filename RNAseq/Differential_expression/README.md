# Figure 4 — RNA-seq differential expression and central carbon metabolism

## Handover from alignment and quantification

Yue (A) mapped the four RNA-seq samples with Geneious RNA and quantified expression in Geneious Prime. The [AQ handover](../AQ/README.md) included chromosome-level CSV files with fractional counts from weighted read assignment. A combined matrix of raw integer counts for all four samples was unavailable at handover. I (YI, B) therefore used an alternative workflow to generate the [count matrix](input/counts.tsv) for DESeq2 in R. I aligned the same untrimmed reads with HISAT2 and used featureCounts to count paired-end fragments per gene. I then used the DESeq2 results to colour the [Figure 4 pathway map](results/Figure4_RNAseq_network.pdf) according to the adjusted p-values and log2 fold changes for reconstructed EC relative to the parental strain.

**I applied the paper’s stated screening criterion of adjusted p < 0.01.** This yielded 208 significant genes (106 upregulated and 102 downregulated), compared with 243 reported in the article. Differences in alignment, annotation and read assignment can affect which genes pass the threshold. Applying the same cutoff to the published supplementary table yielded 194 significant genes. Of these, 160 were also significant in our analysis, and all 160 agreed in direction. Section 5 gives the [gene-by-gene comparison](results/fig4_comparison.csv).

YI (B) carried out this analysis. Yue (A) is the independent validator. We compared the reconstructed EC strain with its parental strain, CEN.PK 113-5D, using four paired-end RNA-seq libraries from [Espinosa et al. (2020)](https://doi.org/10.1038/s41467-020-19390-9).

**The fastest way to reproduce the figure is to start with the included integer count matrix.** Section 3 runs the analysis in RStudio or on CREATE. Section 4 shows how to rebuild the matrix from the eight original FASTQ files.

## 1. Results

DESeq2 identified **208 significant genes** at an adjusted p-value below 0.01. Of these, **106 were upregulated and 102 were downregulated** in reconstructed EC relative to the parent. The complete table contains 7,127 gene IDs.

The map shows 59 distinct genes selected from Figure 4. Four were upregulated, ten were downregulated and 45 did not meet the significance threshold. Repeated labels represent the same gene at different reactions.

[Open the vector PDF](results/Figure4_RNAseq_network.pdf) · [Open the 300 dpi PNG](results/Figure4_RNAseq_network.png) · [View the 59-gene table](results/fig4_pathway_genes.csv)

![RNA-seq expression changes in central carbon metabolism. Blue indicates increased transcript abundance, yellow indicates decreased abundance and white indicates no significant difference.](results/Figure4_RNAseq_network.png)

- **Blue** — DAK2, GLK1, TDH1 and ENO2.
- **Yellow** — RKI1, FBP1, PDC6, CIT1, CIT2, ACO1, IDH1, IDH2, KGD2 and FUM1.
- **White** — adjusted p-value at or above 0.01. All 59 genes had a valid adjusted p-value.

The arrows show reaction directions, with dashed arrows for proposed methanol reactions. The map simplifies the FBA1 reaction by drawing the connection to GAP. Cleavage of F1,6BP produces both GAP and DHAP, which are connected by TPI1. The colour scale represents RNA abundance only. The protein markers and carbon-13 measurements in the published figure come from separate experiments.

## 2. Files and sample assignments

All paths below are relative to `RNAseq/Differential_expression/`. The [QC reports](../QC/) document read quality. The [AQ analysis](../AQ/) used Geneious Prime and weighted counts for ambiguous reads. Those exports contain fractional counts. To obtain integer fragment counts for DESeq2, YI independently mapped the untrimmed reads from these four runs with HISAT2 and counted fragments with featureCounts. The [STAR validation](../AQ_validation/) documents a separate workflow.

| Run | Condition | Biological replicate | HISAT2 alignment rate | Assigned fragments |
|---|---|---:|---:|---:|
| SRR11318268 | Reconstructed EC | 2 | 95.98% | 31,783,997 |
| SRR11318269 | Reconstructed EC | 1 | 96.32% | 32,558,970 |
| SRR11318270 | Parental | 2 | 96.56% | 30,840,982 |
| SRR11318271 | Parental | 1 | 96.86% | 32,032,305 |

The assigned fragment counts are the sums of the four columns in `input/counts.tsv`. The sample order in the table matches the matrix and the R script.

### Inputs

| File | Contents and purpose |
|---|---|
| [counts.tsv](input/counts.tsv) | Tab-separated integer fragment counts. The first column is the S288C gene ID. The four remaining columns are the runs above. There are 7,128 lines including the header. |
| [ena_runs.tsv](input/ena_runs.tsv) | ENA run report for [PRJNA612896](https://www.ebi.ac.uk/ena/browser/view/PRJNA612896). Each row gives the two FASTQ paths and their MD5 values in matching order. |
| [fastq.md5](input/fastq.md5) | One expected checksum per compressed FASTQ, formatted for `md5sum -c`. |
| [fig4_gene_map.csv](input/fig4_gene_map.csv) | The 59 labels selected from the published diagram and their systematic S288C locus IDs. For example, PYK1 maps to YAL038W (CDC19). |
| [paper_transcriptome.csv](input/paper_transcriptome.csv) | Published transcript data for 5,888 loci. The four columns are locus tag, gene symbol, log2 ratio and adjusted p-value, extracted from the `Hoja1` sheet of [Supplementary File 1](../../Paper%20and%20Supplementary%20materials/41467_2020_19390_MOESM2_ESM.xlsx). |

### Scripts

| File | What it does |
|---|---|
| [prepare_inputs.sh](scripts/prepare_inputs.sh) | Downloads missing FASTQs from ENA, checks all eight MD5 values, and downloads and decompresses the S288C FASTA and GTF. |
| [run_aq.sh](scripts/run_aq.sh) | Checks the reads, builds the HISAT2 index, maps each pair of files, sorts and checks the BAMs, then writes `input/counts.tsv`. |
| [run_deseq2.R](scripts/run_deseq2.R) | Validates count values, gene IDs and sample order. Fits the DESeq2 model and exports the full table, significant subset and session information. |
| [build_pathway_table.R](scripts/build_pathway_table.R) | Matches the 59 gene IDs to the complete DESeq2 table and assigns the expression categories. |
| [compare_fig4.R](scripts/compare_fig4.R) | Joins our results to the published data by locus ID, checks two thresholds for the published data and exports lists for YeastMine. |
| [plot_fig4_network.R](scripts/plot_fig4_network.R) | Draws the network using base R graphics. It reads the 59-gene table and calculates colours from the adjusted p-values and log2 fold changes. |
| [run_compare.sh](scripts/run_compare.sh) | Runs the four R scripts in the order shown above. It accepts a local R installation or a CREATE environment at `de_env/`. |

### Results

| File | How to read it |
|---|---|
| [fig4_deseq2_all.csv](results/fig4_deseq2_all.csv) | One row per gene with mean normalised count, log2 fold change, standard error, Wald statistic, p-value and adjusted p-value. An `NA` means the corresponding value is unavailable. |
| [fig4_deseq2_significant.csv](results/fig4_deseq2_significant.csv) | The 208 rows with `padj < 0.01`, plus an `up` or `down` direction. |
| [fig4_deseq2_session.txt](results/fig4_deseq2_session.txt) | R, operating system and package versions from the original CREATE run. |
| [fig4_pathway_genes.csv](results/fig4_pathway_genes.csv) | The 59 plotted genes, their locus IDs, fold changes, adjusted p-values and status. The status labels 上调, 下调 and 未达显著阈值 mean upregulated, downregulated and not significant, respectively. |
| [fig4_comparison.csv](results/fig4_comparison.csv) | Full join of our results and the paper by locus ID. `absent` means the locus is missing from that table. `not_tested` indicates a missing adjusted p-value or fold change. |
| [fig4_pathway_comparison.csv](results/fig4_pathway_comparison.csv) | The same comparison restricted to the 59 genes in the diagram. |
| [yeastmine_up.txt](results/yeastmine_up.txt) and [yeastmine_down.txt](results/yeastmine_down.txt) | One systematic locus ID per line, ready for separate GO and pathway enrichment analyses in [YeastMine](https://yeastmine.yeastgenome.org/yeastmine/bag.do). These are input lists. |
| [Figure4_RNAseq_network.pdf](results/Figure4_RNAseq_network.pdf) and [Figure4_RNAseq_network.png](results/Figure4_RNAseq_network.png) | The final network in vector and raster formats. Use the PDF for printing or zooming in. |

## 3. Reproduce the analysis from the included counts

Run the scripts in a **separate working copy**. They write to `results/` and will replace files with matching names in that copy. Keep the repository version available for comparison.

### Option A — RStudio on a personal computer

1. Copy the whole `Differential_expression` folder to a new location. Keep its `scripts`, `input` and `results` subfolders together.
2. Open RStudio. Choose **Session → Set Working Directory → Choose Directory** and select the copied folder itself.
3. Run the following in the Console. Both lines should return `TRUE`. The second checks the graphics device used for the PDF and PNG.

```r
file.exists("input/counts.tsv")
capabilities("cairo")
```

4. Install DESeq2 once if needed, using [Bioconductor](https://bioconductor.org/packages/release/bioc/html/DESeq2.html). Then check the version.

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("DESeq2", quietly = TRUE)) BiocManager::install("DESeq2")
packageVersion("DESeq2")
```

5. Run these four commands in order. Each script uses the output of the preceding step.

```r
source("scripts/run_deseq2.R", encoding = "UTF-8")
source("scripts/build_pathway_table.R", encoding = "UTF-8")
source("scripts/compare_fig4.R", encoding = "UTF-8")
source("scripts/plot_fig4_network.R", encoding = "UTF-8")
```

6. Open `results/Figure4_RNAseq_network.pdf` and check the totals against Section 1. To regenerate the picture alone from the supplied 59-gene table, run just the last command.

### Option B — KCL CREATE HPC

After [logging in to CREATE](https://docs.er.kcl.ac.uk/CREATE/hpc/access/), start at the repository root. If you already have the repository on CREATE, update the main branch with `git pull --ff-only origin main`. For a first download, run these commands from your home directory.

```bash
git clone --branch main https://github.com/micheliaalbas3499-hub/1002-paper_1-Group19.git &&
cd 1002-paper_1-Group19
```

If you transferred just the `Differential_expression` folder from your laptop, start in its parent directory and use `original="$PWD/Differential_expression"` in the next block.

```bash
original="$PWD/RNAseq/Differential_expression"
test -s "$original/input/counts.tsv" &&
work=$(mktemp -d "/scratch/users/$USER/fig4_XXXXXX") &&
cp -r "$original/." "$work/" &&
cd "$work" &&
pwd
```

Save the printed path. Use that directory for all remaining commands. If you already have a suitable R environment, activate it and check that `Rscript` is available. Otherwise, with Conda available, create the environment below. The original run used R 4.5.3 and DESeq2 1.50.2. Run the environment check with your active `Rscript` if you installed the packages elsewhere.

```bash
CONDA_OVERRIDE_ARCHSPEC=x86_64_v3 conda create -y -p "$PWD/de_env" --override-channels \
  -c conda-forge -c bioconda --strict-channel-priority \
  r-base=4.5.3 bioconductor-deseq2=1.50.2

./de_env/bin/Rscript --vanilla -e 'library(DESeq2); print(packageVersion("DESeq2")); stopifnot(capabilities("cairo"))'
```

Submit the analysis from this directory and record the job number. To rebuild the counts from FASTQs, complete Section 4 first.

```bash
job=$(sbatch --parsable scripts/run_compare.sh) && echo "$job"
sacct -j "$job" --format=JobID,State,Elapsed,ExitCode
```

Check the log after the job starts. If you reconnect, set `job` to the printed job number and return to the working directory first.

```bash
tail -n 40 "fig4_${job}.log"
ls -lh results/Figure4_RNAseq_network.{pdf,png}
```

Look for `COMPLETED` with exit code `0:0`, the three gene counts in Section 1 and two `Saved` messages for the figure. The job log is created when Slurm starts the job.

### Check an independent rerun

In RStudio, keep the working directory set to the rerun. Run the code below and select **fig4_deseq2_significant.csv from the original repository’s results folder** when the file dialog opens. The comparison checks gene identity and direction even if row order changes.

```r
reference_file <- file.choose()
stopifnot(basename(reference_file) == "fig4_deseq2_significant.csv")
original <- dirname(dirname(normalizePath(reference_file)))
stopifnot(normalizePath(original) != normalizePath(getwd()))
for (name in c("fig4_deseq2_significant.csv", "fig4_pathway_genes.csv")) {
  path <- file.path("results", name)
  expected <- read.csv(file.path(original, path), encoding = "UTF-8")
  observed <- read.csv(path, encoding = "UTF-8")
  stopifnot(!anyDuplicated(observed$gene_id),
            setequal(expected$gene_id, observed$gene_id))
  observed <- observed[match(expected$gene_id, observed$gene_id), ]
  field <- if ("direction" %in% names(expected)) "direction" else "status"
  stopifnot(identical(expected[[field]], observed[[field]]))
  print(c(file = name, matched = nrow(observed)))
}
```

The expected matches are 208 and 59. A local rerun with R 4.6.1 and DESeq2 1.52.0 reproduced both sets and all expression categories. Small numerical differences were observed across software versions. The largest absolute difference in adjusted p-value across comparable genes was approximately 0.0000013.

On CREATE, run this check from your working directory after the job finishes. If you reconnected, set `original` to the absolute path of the original `Differential_expression` directory first.

```bash
for file in fig4_deseq2_significant.csv fig4_pathway_genes.csv
do
  diff -u --strip-trailing-cr <(awk -F, 'NR>1 {print $1,$NF}' "$original/results/$file" | LC_ALL=C sort) \
          <(awk -F, 'NR>1 {print $1,$NF}' "results/$file" | LC_ALL=C sort)
done
```

An empty diff means the gene IDs and categories match. The comparison ignores Windows and Linux line-ending differences.

## 4. Rebuild the count matrix from raw FASTQs on CREATE

Use a fresh working copy from Section 3. This route needs space for the eight compressed FASTQs, the reference index, four sorted BAMs and temporary files. Keep the raw data and BAMs in scratch storage.

1. Make the alignment tools available. The original run used HISAT2 2.2.3, samtools 1.25 and Subread 2.1.1.

```bash
CONDA_OVERRIDE_ARCHSPEC=x86_64_v3 conda create -y -p "$PWD/aq_env" --override-channels \
  -c conda-forge -c bioconda --strict-channel-priority \
  hisat2=2.2.3 samtools=1.25 subread=2.1.1
```

2. Submit the input preparation job. By default, it downloads into `raw/`. If you already have the eight ENA files, set `export RNA_FASTQ_DIR=/absolute/path/to/your/fastq_folder` before submitting both jobs. Use a directory containing the original compressed files with the exact names in the manifest.

```bash
prep=$(sbatch --parsable scripts/prepare_inputs.sh) && echo "$prep"
sacct -j "$prep" --format=JobID,State,Elapsed,ExitCode
```

The script uses the ENA paths in `input/ena_runs.tsv` with HTTPS. It resumes partial transfers and checks every MD5. It retrieves the [S288C R64-1-1 genome](https://ftp.ensemblgenomes.ebi.ac.uk/pub/fungi/release-63/fasta/saccharomyces_cerevisiae/dna/Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa.gz) and [Ensembl Fungi release 63 GTF](https://ftp.ensemblgenomes.ebi.ac.uk/pub/fungi/release-63/gtf/saccharomyces_cerevisiae/Saccharomyces_cerevisiae.R64-1-1.63.gtf.gz). The decompressed files are `reference/S288C.fa` and `reference/S288C.gtf`.

3. Wait for `COMPLETED 0:0`. Confirm eight `OK` lines and check the reference files. If a checksum fails, move the affected file aside before resubmitting preparation.

```bash
grep ': OK$' "prepare_${prep}.log"
ls -lh reference/S288C.fa reference/S288C.gtf
```

4. Submit the alignment and counting job.

```bash
aq=$(sbatch --parsable --partition=cpu --time=08:00:00 \
  --cpus-per-task=8 --mem=16G --output=aq_%j.log scripts/run_aq.sh) && echo "$aq"
sacct -j "$aq" --format=JobID,State,Elapsed,ExitCode
```

HISAT2 maps each untrimmed pair of FASTQs. Samtools sorts the alignments and checks each BAM. FeatureCounts uses `-p --countReadPairs -B -s 2 -t exon -g gene_id` to count paired fragments with both ends mapped, using reverse-stranded exon assignments grouped by gene ID. The default settings exclude multimapping and ambiguous assignments.

5. Once the job succeeds, compare the rates and assigned counts with Section 2. Check the regenerated matrix against the repository copy.

```bash
grep -H 'overall alignment rate' logs/SRR*.hisat2.log
grep '^Assigned' results/featurecounts.txt.summary
head -n 4 input/counts.tsv
wc -l input/counts.tsv
```

The original checksum job was 39406171. Alignment and counting job 39406330 completed in 49 minutes 36 seconds. DESeq2 job 39497312 completed in 22 seconds. All three returned exit code `0:0`. To compare all counts with the supplied matrix, set `original` to the absolute path of the repository folder on CREATE, then run `cmp "$original/input/counts.tsv" input/counts.tsv`. A silent return indicates byte-for-byte agreement. Submit `sbatch scripts/run_compare.sh` from the current working directory to analyse the regenerated matrix.

## 5. Comparison with the publication

The published method used Geneious RNA and the DESeq2 implementation in Geneious Pro 11. Both analyses compared reconstructed EC with the parent using untrimmed reads and S288C. The aligner, annotation and counting procedure can affect the results.

| Source | Adjusted p-value cutoff | Up | Down | Total |
|---|---:|---:|---:|---:|
| Paper, reported in the text | < 0.01 | 132 | 111 | 243 |
| Supplementary File 1, recalculated | < 0.01 | 115 | 79 | 194 |
| Supplementary File 1, sensitivity check | < 0.02 | 132 | 111 | 243 |
| This analysis | < 0.01 | 106 | 102 | 208 |

At the stated cutoff of 0.01, **160 significant genes were shared**, including 87 upregulated and 73 downregulated genes. All 160 agreed in direction. The sensitivity check at 0.02 reproduces the totals from the text but does not establish which threshold the authors used.

Among the 59 plotted genes, 57 classifications agreed at 0.01. SDH1 was significantly downregulated in the supplement (`padj = 0.00846`) and fell above the threshold here (`0.02033`). PDC6 was significantly downregulated here (`0.0000840`) and fell above the threshold in the supplement (`0.03168`). The diagram uses our own DESeq2 results at 0.01.

The paper also describes separate GO and pathway enrichment tests for the upregulated and downregulated lists using a genome-wide background and Holm–Bonferroni correction. The two YeastMine files supply the gene lists for that follow-up analysis.

**References** · [Article and Figure 4](https://www.nature.com/articles/s41467-020-19390-9#Fig4) · [RNA-seq methods](https://research-management.mq.edu.au/ws/portalfiles/portal/135659803/Publisher_version.pdf#page=9) · [DESeq2 guide](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)

