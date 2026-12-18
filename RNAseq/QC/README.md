# RNA-seq Quality Control

## Aim

To assess the quality of the raw RNA-seq sequencing reads before alignment and gene expression analysis for the reproduction of Figure 4.

## Software

- FastQC v0.12.1
- MultiQC v1.28
- CREATE HPC

## Input Data

Four paired-end RNA-seq samples from BioProject PRJNA612896 were analysed, resulting in eight FASTQ files.

| Sample | Condition | Replicate |
|---|---|---|
| SRR11318271 | Control | 1 |
| SRR11318270 | Control | 2 |
| SRR11318269 | Evolved reconstructed | 1 |
| SRR11318268 | Evolved reconstructed | 2 |

## Methodology

FastQC was used to assess the quality of each raw FASTQ file. MultiQC was then used to combine the eight FastQC reports into a single summary report.

## Results

- All eight FASTQ files were successfully analysed.
- Mean per-base quality scores were above Q30.
- GC content ranged from 41% to 42%.
- Adapter content passed across all eight files.
- High sequence duplication and base composition bias were observed.
- Overrepresented sequences were detected in reverse reads.

Following group discussion, untrimmed reads were selected for downstream alignment to follow the original publication's methodology.

## Reproducing the Analysis

Log into CREATE HPC, navigate to the directory containing the script and submit the job using:

```bash
sbatch rnaseq_qc.sh
```

The script generates individual FastQC reports and a combined MultiQC report.

## Output Files

- `rnaseq_qc.sh`: annotated quality control script.
- `FastQC/`: individual HTML reports and ZIP files.
- `MultiQC/`: combined HTML report and summary data.
- `rnaseq_qc_39292636.log`: HPC job log.

## Reproducibility

The original publication did not specify the software used for raw sequencing quality control. Therefore, FastQC and MultiQC were selected as standard alternative tools.

## Author

Megi Nastasaj — Group 19
