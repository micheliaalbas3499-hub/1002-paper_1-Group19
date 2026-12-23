# WGS Variant Analysis Validation

## Aim

To check the predicted effects of the YGR067C variants and protein lengths reported in `WGS/Variant_analysis`, which were used to recreate Figure 2b of Espinosa et al. (2020).

## Input data

- Reference genome: `WGS/AQ/method2/Geneious/reference/GCA_000269885.1_ASM26988v1_genomic.fna`

- Variant calls: `WGS/Variant_analysis/results/YGR067C_variants.csv`

- Original results: `codon_analysis.csv` and `predicted_lengths.csv` in `WGS/Variant_analysis/results/`

The YGR067C gene is located on the reverse strand of chromosome `CM001528.1`, at positions 622090–624504 in the CEN.PK113-7D reference genome.

## Methods

The variant positions and genotypes were read from the CSV file. The YGR067C sequence was extracted from the reference genome, and the corresponding variants were applied to each sample.

The sequences were reverse-complemented to obtain the coding strand. Codon changes and the first in-frame stop codon were then calculated to determine the predicted protein lengths.

The results were compared with those from the original variant analysis.

The analysis was performed using Python 3.13.

## Results

### Codon changes

All four variants gave the same codon changes as the original analysis.

| Lineage | Position | REF → ALT | Codon change | Effect     |
| ------- | -------- | --------- | ------------ | ---------- |
| A       | 623717   | G → C     | TCA → TGA    | S263*      |
| B       | 622627   | AT → A    | GAT → GTT    | D626Vfs*21 |
| C       | 623329   | G → C     | TAC → TAG    | Y392*      |
| C       | 623322   | A → T     | TTT → ATT    | F395I      |

### Predicted protein lengths

| Sample           | First stop codon | Protein length (aa) |
| ---------------- | ---------------- | ------------------- |
| Reference        | 805              | 804                 |
| yMCa (Lineage A) | 263              | 262                 |
| yMCb (Lineage B) | 646              | 645                 |
| yMCc (Lineage C) | 392              | 391                 |
| yeCa             | 805              | 804                 |
| yeCb             | 805              | 804                 |
| yeCc             | 805              | 804                 |

All seven predicted protein lengths matched the original results.

Compared with the 804-aa reference protein:

- Lineage A: 542 aa shorter

- Lineage B: 159 aa shorter

- Lineage C: 413 aa shorter

For Lineage B, the single-nucleotide deletion causes a frameshift at codon 626, with a premature stop at codon 646. This gives a protein length of 645 aa, consistent with the reproduced Figure 2b.

The calculated shortening is 159 aa, compared with 160 aa reported in the paper. The reason for this one-amino-acid difference remains unclear.

## Files

```
Variant_analysis_validation/
├── scripts/
│   └── verify_variants.py
├── results/
│   ├── independent_codons.csv
│   └── independent_lengths.csv
└── README.md
```

- `verify_variants.py` — Sequence reconstruction, codon changes and protein length calculations.

- `independent_codons.csv` — Codon changes for the four variants.

- `independent_lengths.csv` — Predicted protein lengths for the reference and six samples.

## Reproducing the analysis

From the repository root, run:

```
uv run --python 3.13 WGS/Variant_analysis_validation/scripts/verify_variants.py
```

The script uses only Python standard libraries.

## Notes

This validation covers the codon changes and predicted protein lengths based on the existing variant calls. Alignment and variant calling were not repeated here.

The results agree with the group's variant analysis and the protein lengths shown in Figure 2b. The 159-aa shortening in Lineage B remains one amino acid different from the original paper.
