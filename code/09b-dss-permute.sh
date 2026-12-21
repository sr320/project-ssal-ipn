#!/bin/bash
#SBATCH --job-name=09b-dss-perm
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=2:00:00
#SBATCH --array=1-20
#SBATCH --output=logs/%x_%A_%a.out
# Null runs for code/09-dss.sh: the same model on the same windows with the
# group labels shuffled, to measure how many windows pass FDR 0.05 when
# there is no treatment effect. Labels are shuffled among libraries that
# share the same covariate values (QC cluster and sex), so the covariates
# stay real. One permutation per array task; only summary.tsv is kept.
#
# Defaults match the reference run without the outlier library:
#   ~ group + qc_cluster + sex_sdY, without G1_HK5
# On genes or promoters (after code/10-features.sh):
#   sbatch --export=ALL,UNIT=gene code/09b-dss-permute.sh
# Depth check: thin the reads and repeat, real labels as task 0. The read
# filter applies before thinning, so all depths test the same windows:
#   for f in 1 0.5 0.25; do sbatch --array=0-20 --export=ALL,SET=depth-$f,DOWNSAMPLE=$f,MIN_READS=20 code/09b-dss-permute.sh; done
# Chance rate for the sex test (shuffle sex within genetic group; cells of
# treatment by genetic group are too small to shuffle within):
#   sbatch --array=0-20 --export="ALL,SET=sex,PERMUTE_VAR=sex_sdY,PERMUTE_STRATA=genetic_group,FORMULA=group + genetic_group + sex_sdY" code/09b-dss-permute.sh
# Windows with polymorphic CpGs left out (after code/16-snp-mask.sh):
#   sbatch --array=0-20 --export="ALL,TILE_SUFFIX=-snpmask,SET=snpmask-global-adj,FORMULA=group + qc_cluster + sex_sdY + global_meth" code/09b-dss-permute.sh
# Collinearity-free fixed global-shift adjustment:
#   sbatch --array=0-100 --export="ALL,RELEASE=v2,TILE_SUFFIX=-snpmask,SET=B-offset,GLOBAL_OFFSET=global_meth_v2,FORMULA=group + genetic_group + sex_sdY" code/09b-dss-permute.sh
# Other settings:
#   sbatch --export=ALL,EXCLUDE=,FORMULA=group,SET=group-only code/09b-dss-permute.sh
# Each task rebuilds dss/perm-<SET>/permutations.tsv from the finished
# permutations and pushes it to gannet.
set -uo pipefail
source code/00-config.sh
TILE=${TILE:-1000}
UNIT=${UNIT:-window}
DSS=$WORK/dss
SET=${SET:-no-G1_HK5}
if [ "$UNIT" = window ]; then
  TILES=$QC/sample-qc/tiles-$TILE${TILE_SUFFIX:-}; FEATURES=""
  [ -z "${TILE_SUFFIX:-}" ] || [ -f "$TILES/all.done" ] || { echo "no finished windows in $TILES (TILE_SUFFIX=-snpmask needs code/16-snp-mask.sh)"; exit 1; }
else
  [ -z "${TILE_SUFFIX:-}" ] || { echo "TILE_SUFFIX applies to windows only"; exit 1; }
  TILES=$WORK/${FEATURES_DIR:-features}/$UNIT; FEATURES=$WORK/features/$UNIT.features.tsv; SET=$UNIT-$SET
  [ -f "$WORK/${FEATURES_DIR:-features}/$UNIT.done" ] || { echo "run code/10-features.sh first"; exit 1; }
fi
FORMULA=${FORMULA-group + qc_cluster + sex_sdY}
EXCLUDE=${EXCLUDE-G1_HK5}
n=${SLURM_ARRAY_TASK_ID:-1}
RUN=perm-$SET/p$(printf %03d "$n")
mkdir -p "$DSS/perm-$SET" logs

if [ ! -f "$DSS/$RUN/done" ]; then
  run env R_LIBS_USER="$CORE/tools/Rlib" FORMULA="$FORMULA" EXCLUDE="$EXCLUDE" PERMUTE="$n" SUMMARY_ONLY=1 \
    MIN_READS="${MIN_READS:-10}" MIN_CPGS="${MIN_CPGS:-3}" FEATURES="$FEATURES" CALL_DMR="${CALL_DMR:-0}" DOWNSAMPLE="${DOWNSAMPLE:-1}" \
    GLOBAL_OFFSET="${GLOBAL_OFFSET:-}" OFFSET_SEED="${OFFSET_SEED:-1}" \
    PERMUTE_VAR="${PERMUTE_VAR:-group}" PERMUTE_STRATA="${PERMUTE_STRATA:-}" \
    Rscript code/09-dss.R "$SAMPLES" "$TILES" "$DSS" "$TILE" "$RUN" || exit 1
  touch "$DSS/$RUN/done"
fi

# combined table of every finished permutation (header once)
tmp=$(mktemp "$DSS/perm-$SET/.permutations.XXXXXX")
first=1
for f in "$DSS/perm-$SET"/p*/summary.tsv; do
  [ -f "$(dirname "$f")/done" ] || continue
  if [ "$first" = 1 ]; then cat "$f"; first=0; else tail -n +2 "$f"; fi
done > "$tmp" && chmod 644 "$tmp" && mv "$tmp" "$DSS/perm-$SET/permutations.tsv"   # mktemp files are private; gannet serves it
to_gannet "dss/perm-$SET/permutations.tsv" || echo "push to gannet failed; table stays in $DSS/perm-$SET"
