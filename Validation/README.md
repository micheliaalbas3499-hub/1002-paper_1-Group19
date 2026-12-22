# Independent RNA-seq Validation

STAR v2.7.11b was used to independently repeat
alignment and reverse-stranded gene quantification
for all four RNA-seq samples.

All 16 tested alignment metrics matched exactly.
All 25,908 gene count values were reproduced
with 100% agreement.

The original trimmed reads and S288C reference
index were reused. SAM/BAM output was disabled.

These results demonstrate computational
reproducibility of the tested alignment and
quantification results.
