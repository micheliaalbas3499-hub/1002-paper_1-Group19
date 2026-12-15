# WGS Quality Control 

### Aim and methods

Raw WGS reads from six *Saccharomyces cerevisiae* samples (SRR11318247–SRR11318252; three methanol + yeast extract and three yeast extract-only controls) were assessed on KCL CREATE HPC using **FastQC v0.12.1** and **MultiQC v1.28**. These tools were selected independently because Espinosa et al. (2020) did not specify their raw-read QC software. No additional trimming or read filtering was performed, consistent with the paper's use of untrimmed reads.

### Results and interpretation

| QC metric | Result |
|---|---|
| Read counts | 11.66–18.92 million reads per sample (R1 + R2); equal mate counts |
| GC content | 39% in all files |
| Read length | 35–151 bp; median 151 bp |
| Sequence quality | PASS in all 12 files; R2 quality slightly lower towards the read end |
| Adapter content and overrepresented sequences | PASS in all files |
| Per-base sequence content | FAIL in all files; bias mainly in the first 10–15 bp and at the read end |
| Sequence length distribution | WARNING in all files; variable read lengths |
| Sequence duplication | WARNING in all files; estimated duplication 41.0–49.4% |

The shared base-composition bias may reflect Nextera XT library preparation. Duplication may be associated with the small yeast genome, sequencing depth or library amplification; its cause cannot be established from FastQC alone. The observed read-length variation is not evidence that trimming was performed in this workflow.

### Reproducibility and conclusion

Approximately 99.68–99.98% of reads fell into FastQC mean-read-quality bins of Q20 or higher. The paper reported approximately 80% at Q20 for methanol-evolved lineage B, but no comparably low-quality file was observed here. The original Q20 calculation method and lineage-to-run mapping were not established from the QC reports, limiting direct comparison. These estimates are not per-base Q20 percentages.

Overall, the data support proceeding with all six samples without additional trimming. Mapping quality, coverage and variant support should be assessed downstream. Independent QC reruns by Yi were reported to match the original results across all 12 FASTQ files.

### Repository files

- `scripts/WGS_QC.sh`: QC analysis script.
- `results/fastqc/`: individual FastQC reports.
- `results/multiqc/`: combined MultiQC report and supporting data.
