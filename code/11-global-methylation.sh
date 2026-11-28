#!/bin/bash
#SBATCH --job-name=11-global
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=1:00:00
#SBATCH --output=logs/%x_%j.out
# Overall CpG methylation in infected against control fish, by context, with
# conversion, depth, sex and QC cluster as covariates (item A of
# plan/additional-analyses.md). Uses the window counts from
# code/08-sample-qc.sh and the gene and promoter counts from
# code/10-features.sh; conversion and depth per library come from
# docs/metrics.js. Results go to gannet under output/global/.
set -uo pipefail
source code/00-config.sh
TILE=${TILE:-1000}
OUT=$WORK/global
[ -f "$QC/sample-qc/sample-qc.done" ] || { echo "run code/08-sample-qc.sh first"; exit 1; }
run Rscript code/11-global-methylation.R "$SAMPLES" "$QC/sample-qc/tiles-$TILE" "$WORK/features" docs/metrics.js "$OUT" || exit 1
to_gannet "global/*.tsv" "global/*.pdf" "global/*.png" || echo "push to gannet failed; results stay in $OUT"
