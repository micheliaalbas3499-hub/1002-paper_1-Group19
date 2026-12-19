# WGS Variant Analysis – Megi (C)

## Aim

To investigate the molecular consequences of the YGR067C variants identified in the three methanol-evolved yeast lineages and reproduce Figure 2b from Espinosa et al. (2020).

## Methodology

The independently validated variant calls were analysed using Python and the CEN.PK 113-7D reference genome. Genomic coordinates were converted into coding sequence positions, accounting for the reverse-strand orientation of YGR067C.

Reference and mutant codons were compared to determine the predicted molecular consequences of each variant. Matplotlib was used to visualise the predicted protein truncations.

## Results

| Lineage | Protein mutation | Protein length (aa) | Shortening (aa) |
|---|---|---:|---:|
| Reference | None | 804 | 0 |
| A | S263* | 262 | 542 |
| B | D626Vfs*21 | 645 | 159 |
| C | Y392* | 391 | 413 |

Lineages A and C contained nonsense mutations, whereas lineage B contained a single-nucleotide deletion resulting in a frameshift and premature termination.

An additional substitution in lineage C was predicted to cause a Phe395Ile change when analysed individually. However, this variant occurred downstream of the premature stop codon at position 392.

The predicted lineage B protein was shortened by 159 amino acids rather than the 160 reported in the original publication. Independent sequence analysis confirmed histidine at codon 645 and a stop codon at position 646.

## Software

- Python
- SAMtools 1.20
- Matplotlib 3.11.2
- CREATE HPC

## Repository contents

- scripts/analyse_variants.py: annotated variant analysis.
- scripts/plot_figure2b.py: figure generation.
- results/YGR067C_variants.csv: validated variant calls.
- results/codon_analysis.csv: computational codon analysis.
- results/variant_interpretation.csv: molecular interpretation.
- results/predicted_lengths.csv: predicted protein lengths.
- figures/Figure2b.png: high-resolution figure.
- figures/Figure2b.pdf: vector figure.

## Reproducing the analysis

Following completion of the Method 1 WGS pipeline and preparation of the plotting environment, run the scripts from the project root:

```bash
./envs/fig2b_mamba/bin/python WGS/Variant_analysis/scripts/analyse_variants.py

./envs/fig2b_plotting/bin/python WGS/Variant_analysis/scripts/plot_figure2b.py
```

The figures are generated using the independently reproduced protein length predictions.

## Conclusion

The analysis identified predicted protein truncations in all three methanol-evolved lineages, supporting the principal finding of the original study. A minor discrepancy of one amino acid was observed for lineage B, and its cause remains unconfirmed.

## Reference

Espinosa et al. (2020). Adaptive laboratory evolution of native methanol assimilation in Saccharomyces cerevisiae. Nature Communications, 11, 5564. https://doi.org/10.1038/s41467-020-19390-9
