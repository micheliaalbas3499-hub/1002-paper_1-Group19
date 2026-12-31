#!/usr/bin/env bash
#SBATCH --job-name=fig4_de
#SBATCH --partition=cpu
#SBATCH --time=00:20:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --output=fig4_%j.log
set -euo pipefail

# Run from a working copy of Differential_expression.
cd "${SLURM_SUBMIT_DIR:-$PWD}"
rscript="${RSCRIPT:-Rscript}"
if [[ -z "${RSCRIPT:-}" && -x de_env/bin/Rscript ]]; then
    rscript="$PWD/de_env/bin/Rscript"
fi

for script in run_deseq2 build_pathway_table compare_fig4 plot_fig4_network; do
    echo "Running scripts/$script.R"
    "$rscript" --vanilla "scripts/$script.R"
done
