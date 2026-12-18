# RNA-seq Gene Expression Quantification

## 1. Overview

This analysis forms part of the reproduction of Figure 4 from Espinosa et al. (2020), *Adaptive laboratory evolution of native methanol assimilation in Saccharomyces cerevisiae*.

Gene expression levels were calculated from four previously aligned paired-end RNA-seq samples using Geneious Prime.

## 2. Input Data

| SRA Accession | Condition | Replicate |
|---|---|---|
| SRR11318268 | Reconstructed EC | 2 |
| SRR11318269 | Reconstructed EC | 1 |
| SRR11318270 | Parental Control | 2 |
| SRR11318271 | Parental Control | 1 |

The reads were previously mapped to the *Saccharomyces cerevisiae* S288C reference genome (SGD R64.2.1).

## 3. Methods

**Software:** Geneious Prime 2027.0.2

**Alignment settings:**
- Mapper: Geneious RNA
- Sensitivity: Medium
- RNA-seq mapping method: Span annotated introns
- Intron annotation type: mRNA
- Trimming: None

**Expression quantification settings:**
- Tool: Calculate Expression Levels
- Annotation type: CDS
- Ambiguously mapped reads: Count as partial matches (`weighted`)

For each sample, the 17 chromosome alignment documents (16 nuclear chromosomes and the mitochondrial chromosome) were selected together for expression quantification.

Expression annotations were generated and exported as CSV files using the Geneious graphical interface.

## 4. Results

Expression data were exported for all four samples.

Each sample contains:
- 17 chromosome-specific CSV files
- 6,886 expression records
- 6,697 distinct annotation names

The exported data include raw read counts and raw fragment counts, as well as normalised expression measurements where available.

Results are organised by sample accession and chromosome.

## 5. Repository Structure

```text
Quantification/
├── results/
│   ├── SRR11318268/
│   ├── SRR11318269/
│   ├── SRR11318270/
│   └── SRR11318271/
└── README.md
```

Each sample folder contains its chromosome-specific expression CSV files.

## 6. Notes for Downstream Analysis

These files preserve the Geneious quantification results.

Before downstream differential expression analysis in R:

1. Combine chromosome-specific counts across the four samples using consistent feature identifiers.
2. Resolve duplicated CDS names or records appropriately.
3. Note that weighted counting may produce fractional counts.
4. Prepare an appropriate non-negative integer raw count matrix for DESeq2, with a documented counting strategy.
5. Use sample metadata to define the experimental conditions.

TPM, FPKM and RPKM values should not be used as raw count inputs for DESeq2. Fractional counts should not be rounded without a justified and documented approach.

**The exported CSV files are intermediate quantification results and are not yet a validated DESeq2-ready count matrix.**

## 7. Reproducibility

The alignment scripts and mapping parameters are documented separately in `RNAseq/Alignment/`.

Gene expression quantification was performed through the Geneious Prime graphical interface using the settings specified above.

The original FASTQ files and large Geneious alignment files are retained on KCL CREATE HPC and are not uploaded to GitHub.


# RNA-seq 基因表达定量

## 1. 分析概述

本分析属于 Espinosa et al. (2020) 论文 Figure 4 的复现工作。

使用 Geneious Prime 对已经完成比对的四个双端 RNA-seq 样本进行基因表达定量。

## 2. 输入数据

| 样本 | 实验条件 | 重复 |
|---|---|---|
| SRR11318268 | 重构 EC 组 | 2 |
| SRR11318269 | 重构 EC 组 | 1 |
| SRR11318270 | 亲本对照组 | 2 |
| SRR11318271 | 亲本对照组 | 1 |

所有样本此前均比对至酿酒酵母 S288C 参考基因组（SGD R64.2.1）。

## 3. 分析方法

**软件：** Geneious Prime 2027.0.2

**比对设置：**
- 比对算法：Geneious RNA
- 灵敏度：Medium
- RNA-seq 比对方式：允许跨越已注释内含子
- 内含子注释类型：mRNA
- 修剪：不进行

**表达定量设置：**
- 使用 Calculate Expression Levels
- 注释类型：CDS
- 多重比对 reads：按比例分配计数（weighted）

每个样本同时选择 17 条染色体的 Alignment 文件进行表达定量，包括 16 条核染色体和 1 条线粒体染色体。

计算结束后，通过 Geneious 图形界面将表达量注释导出为 CSV。

## 4. 分析结果

四个样本均已导出表达量数据。

每个样本包含：
- 17 个染色体 CSV 文件
- 6,886 条表达量记录
- 6,697 个不同的注释名称

数据包含 Raw Read Count、Raw Fragment Count，以及导出文件中提供的标准化表达量。

所有结果按照样本编号和染色体分别保存。

## 5. GitHub 文件结构

`Quantification/results/` 下有四个 SRR 样本文件夹，每个文件夹包含相应染色体的表达量 CSV。

`Quantification/README.md` 用于记录方法与结果。

## 6. 后续分析注意事项

这些 CSV 保存的是 Geneious 的原始表达定量结果。

在 R 中进行差异表达分析前，组员需要：

1. 根据一致的基因或特征编号，将四个样本的染色体数据整合。
2. 正确处理重复的 CDS 名称及记录。
3. 注意 weighted counting 会产生小数计数。
4. 使用合理且有记录的计数策略，生成适用于 DESeq2 的非负整数原始计数矩阵。
5. 结合样本元数据区分实验组与对照组。

不能将 TPM、FPKM、RPKM 直接作为 DESeq2 的原始计数输入，也不能未经说明直接对小数计数进行四舍五入。

**目前这些 CSV 是表达定量的中间结果，还不是经过验证、能够直接用于 DESeq2 的计数矩阵。**

## 7. 可复现性

RNA-seq Alignment 的脚本及参数记录在 `RNAseq/Alignment/`。

表达定量通过 Geneious Prime 图形界面完成，使用上述设置。

原始 FASTQ 文件及大型 Geneious Alignment 文件保留在 KCL CREATE HPC，不上传 GitHub。
