#!/bin/bash
#SBATCH --job-name=15-variability
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=3:00:00
#SBATCH --output=logs/%x_%j.out
# Between-fish variability of methylation by treatment group, beyond read
# sampling and beyond the genetic-group split (item E of
# plan/additional-analyses.md), on the 1 kb windows of code/08-sample-qc.sh.
# Results go to gannet under output/variability/.
set -uo pipefail
source code/00-config.sh
TILE=${TILE:-1000}
run Rscript code/15-variability.R "$SAMPLES" "$QC/sample-qc/tiles-$TILE" "$WORK/variability" || exit 1
to_gannet "variability/*.tsv" "variability/*.pdf" "variability/*.png" || echo "push to gannet failed"
