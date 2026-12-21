#!/bin/bash
#SBATCH --job-name=09-dss
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=4:00:00
#SBATCH --array=1-3
#SBATCH --output=logs/%x_%A_%a.out
# Differential methylation between groups (G2 vs G1, G6 vs G1, G6 vs G2) on
# the 1 kb windows made by code/08-sample-qc.sh, with DSS's multi-factor
# model (code/09-dss.R). Three runs, one array task each:
#
#   1  main          ~ group + qc_cluster + sex_sdY, all 18 libraries
#   2  no-G1_HK5     same model without the outlier library G1_HK5
#   3  group-only    ~ group, all 18 libraries (what the covariates change)
#
# qc_cluster (the two-cluster split found in sample QC) and sex_sdY (from
# reads at sdY) are columns of data/samples.tsv. If the container lacks DSS
# it is installed once into lab group storage ($CORE/tools/Rlib).
#
# The same runs on genes or promoters instead of windows (after
# code/10-features.sh); run names get the unit as a prefix, e.g. gene-main:
#   sbatch --export=ALL,UNIT=gene code/09-dss.sh
#   sbatch --export=ALL,UNIT=promoter code/09-dss.sh
# SNP-masked counts (code/10-features.sh with SNP_POSITIONS): add FEATURES_DIR=features-snpmask.
#
# A single custom run:
#   sbatch --array=1 --export=ALL,RUN=mytest,FORMULA="group + sex_sdY",EXCLUDE=G6_HK3 code/09-dss.sh
# Collinearity-free fixed global-shift adjustment (recommended alternative to
# putting global_meth_v2 as a free slope in FORMULA):
#   sbatch --array=1 --export="ALL,RELEASE=v2,TILE_SUFFIX=-snpmask,RUN=B-offset,EXCLUDE=G1_HK5,GLOBAL_OFFSET=global_meth_v2,FORMULA=group + genetic_group + sex_sdY" code/09-dss.sh
# Windows with polymorphic CpGs left out (code/16-snp-mask.sh): add
# TILE_SUFFIX=-snpmask; see that script for the full command.
# Results go to gannet under output/dss/<run>/.
set -uo pipefail
source code/00-config.sh
TILE=${TILE:-1000}
UNIT=${UNIT:-window}
DSS=$WORK/dss
mkdir -p "$DSS" "$CORE/tools/Rlib" logs
if [ "$UNIT" = window ]; then
  TILES=$QC/sample-qc/tiles-$TILE${TILE_SUFFIX:-}; FEATURES=""; PREFIX=""
  [ -f "$QC/sample-qc/sample-qc.done" ] || { echo "run code/08-sample-qc.sh first"; exit 1; }
  [ -z "${TILE_SUFFIX:-}" ] || [ -f "$TILES/all.done" ] || { echo "no finished windows in $TILES (TILE_SUFFIX=-snpmask needs code/16-snp-mask.sh)"; exit 1; }
else
  [ -z "${TILE_SUFFIX:-}" ] || { echo "TILE_SUFFIX applies to windows only"; exit 1; }
  TILES=$WORK/${FEATURES_DIR:-features}/$UNIT; FEATURES=$WORK/features/$UNIT.features.tsv; PREFIX="$UNIT-"
  [ -f "$WORK/${FEATURES_DIR:-features}/$UNIT.done" ] || { echo "run code/10-features.sh first"; exit 1; }
fi

if [ -z "${RUN:-}" ]; then
  case "${SLURM_ARRAY_TASK_ID:-1}" in
    1) RUN=main;       FORMULA="group + qc_cluster + sex_sdY"; EXCLUDE="" ;;
    2) RUN=no-G1_HK5;  FORMULA="group + qc_cluster + sex_sdY"; EXCLUDE="G1_HK5" ;;
    3) RUN=group-only; FORMULA="group";                        EXCLUDE="" ;;
    *) echo "no run defined for task ${SLURM_ARRAY_TASK_ID}"; exit 1 ;;
  esac
fi
RUN=$PREFIX$RUN
[ -f "$DSS/$RUN/done" ] && { echo "$RUN already done"; exit 0; }

run env R_LIBS_USER="$CORE/tools/Rlib" FORMULA="${FORMULA:-group + qc_cluster + sex_sdY}" EXCLUDE="${EXCLUDE:-}" \
  MIN_READS="${MIN_READS:-10}" MIN_CPGS="${MIN_CPGS:-3}" FEATURES="$FEATURES" CALL_DMR="${CALL_DMR:-0}" \
  GLOBAL_OFFSET="${GLOBAL_OFFSET:-}" OFFSET_SEED="${OFFSET_SEED:-1}" \
  Rscript code/09-dss.R "$SAMPLES" "$TILES" "$DSS" "$TILE" "$RUN" || exit 1
touch "$DSS/$RUN/done"
to_gannet "dss/$RUN/*.tsv" "dss/$RUN/*.tsv.gz" "dss/$RUN/*.pdf" \
  || echo "push to gannet failed; results stay in $DSS/$RUN"
