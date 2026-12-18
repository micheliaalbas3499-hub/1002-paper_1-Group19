#!/bin/bash
#SBATCH --job-name=RNAseq_Geneious
#SBATCH --partition=msc_appbio
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=22G
#SBATCH --output=alignment/RNAseq/logs/%x_%j.log

set -euo pipefail

# 1. Project directories
BASE=/scratch/users/k26111026/group_project_1002
GENEIOUS="$BASE/software/geneious/GeneiousPrime2027/geneious"
OUT="$BASE/alignment/RNAseq"

cd "$BASE"

# 2. Geneious database
DB="LOCAL:RNAseq_Figure4"
REF_NAME="${REF_NAME:-S288C_R64-2-1_Annotated}"
REF="$DB/Reference/$REF_NAME"

# 3. Sample selection
SAMPLE="${1:?Please provide an SRR accession}"

case "$SAMPLE" in
    SRR11318268|SRR11318269|SRR11318270|SRR11318271)
        ;;
    *)
        echo "ERROR: Unknown sample $SAMPLE"
        exit 1
        ;;
esac

READS="$DB/Raw_Reads/$SAMPLE"

# 4. Output and temporary directories
RESULT="$OUT/geneious/${SAMPLE}_${SLURM_JOB_ID}"
export TMPDIR="$OUT/tmp/$SLURM_JOB_ID"

mkdir -p "$RESULT" "$TMPDIR"

# 5. Java memory and CPU settings
HEAP_MB=$((SLURM_MEM_PER_NODE * 3 / 4))

export _JAVA_OPTIONS="-Xmx${HEAP_MB}m -XX:SoftMaxHeapSize=${HEAP_MB}m -XX:ActiveProcessorCount=${SLURM_CPUS_PER_TASK} -Djava.io.tmpdir=$TMPDIR"

unset DISPLAY

# 6. Record job information
echo "Start: $(date)"
echo "Node: $(hostname)"
echo "Job ID: $SLURM_JOB_ID"
echo "Sample: $SAMPLE"
echo "Reference: $REF"
echo "Reads: $READS"
echo "Java heap: ${HEAP_MB} MB"

test -x "$GENEIOUS"

# 7. Save CLI usage information
"$GENEIOUS" --advanced > "$RESULT/CLI_help.txt" 2>&1

# 8. RNA-seq alignment parameters
OPTIONS=(
    "method.algorithm.referenceAssembly=GeneiousRNA.reference"
    "method.GeneiousRNA.reference.sensitivity=medium"
    "method.GeneiousRNA.reference.RNASeqMethod=spanAnnotations"
    "method.GeneiousRNA.reference.intronType=mRNA"
    "trimOptions.method=noTrim"
    "results.saveReport=true"
    "results.generateContigs=true"
    "results.generateConsensusSequencesReference=false"
)

printf '%s\n' "${OPTIONS[@]}" > "$RESULT/mapping_parameters.txt"

# 9. Map paired-end reads to the annotated genome
echo "Starting Geneious RNA alignment..."

"$GENEIOUS" \
    --input "$REF" "$READS" \
    --operation "map_to_reference(s)" \
    --options "${OPTIONS[@]}" \
    --output "$RESULT/${SAMPLE}_mapped.geneious"

# 10. Check output
test -s "$RESULT/${SAMPLE}_mapped.geneious"

echo "Mapping output created"
ls -lh "$RESULT"
echo "End: $(date)"

