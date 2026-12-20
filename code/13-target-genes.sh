#!/bin/bash
#SBATCH --job-name=13-targets
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=1:00:00
#SBATCH --output=logs/%x_%j.out
# Targeted tests on the pre-specified gene list (data/target-genes.tsv) from
# the all-gene and all-promoter DSS results of two reference runs, both
# without G1_HK5 and with genetic group and sex as covariates:
#   ref-adj  also adjusted for each library's overall methylation (primary)
#   ref      not adjusted (secondary)
# Make those runs first, for gene and for promoter:
#   F="group + genetic_group + sex_sdY"
#   sbatch --array=1 --export="ALL,UNIT=gene,RUN=ref,EXCLUDE=G1_HK5,FORMULA=$F" code/09-dss.sh
#   sbatch --array=1 --export="ALL,UNIT=gene,RUN=ref-adj,EXCLUDE=G1_HK5,FORMULA=$F + global_meth" code/09-dss.sh
# Results go to gannet under output/targets/.
set -uo pipefail
source code/00-config.sh
# TARGETS_OUT (default targets) names the output folder under $WORK, e.g.
# targets-sensitivity for the pre-registered sensitivity runs.
OUTD=${TARGETS_OUT:-targets}
run Rscript code/13-target-genes.R data/target-genes.tsv "$WORK/dss" "$WORK/$OUTD" ${RUNS:-ref-adj ref} || exit 1
to_gannet "$OUTD/*.tsv" || echo "push to gannet failed; results stay in $WORK/$OUTD"
