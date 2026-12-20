#!/bin/bash
#SBATCH --job-name=19-cpg-tables
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=60G
#SBATCH --time=4:00:00
#SBATCH --output=logs/%x_%j.out
# Single-CpG tables for the exploratory CpG and region tests of the v2
# pre-registration (section 7), in the format code/09-dss.R reads for windows
# (chr start meth total cpgs, with cpgs = 1), so code/09-dss.sh and
# code/09b-dss-permute.sh run on them with TILE=1.
#
#   1. Per library, CpGs (strand-merged) with MIN_READS or more reads, minus
#      CpGs whose C or G is in SNP_POSITIONS.
#   2. Keep only CpGs that pass in every library not in EXCLUDE.
# Output: $QC/sample-qc/tiles-1-cpg$MIN_READS-snpmask/<library>.tsv.gz and all.done.
#   sbatch --export=ALL,RELEASE=v2 code/19-cpg-tables.sh
# then, for example:
#   sbatch --export=ALL,RELEASE=v2,TILE=1,TILE_SUFFIX=-cpg5-snpmask,MIN_READS=5,MIN_CPGS=1,CALL_DMR=1,EXCLUDE=G1_HK5,RUN=A-cpg5,FORMULA="group + genetic_group + sex_sdY + global_meth_v2" code/09-dss.sh
set -uo pipefail
source code/00-config.sh
MIN_READS=${MIN_READS:-5}
EXCLUDE=${EXCLUDE-G1_HK5}
SNP_POSITIONS=${SNP_POSITIONS:-$CORE/snp-positions-run1.tsv.gz}
OUT=$QC/sample-qc/tiles-1-cpg$MIN_READS-snpmask
mkdir -p "$OUT/tmp" logs
[ -s "$SNP_POSITIONS" ] || { echo "no SNP list at $SNP_POSITIONS"; exit 1; }
[ -f "$OUT/all.done" ] && { echo "already done: $OUT"; exit 0; }

libs=""
for s in $(all_samples); do case ",$EXCLUDE," in *",$s,"*) ;; *) libs="$libs $s" ;; esac; done
n=$(echo $libs | wc -w)

# ---- 1: per library, passing CpGs ------------------------------------------------
one() {
  local s=$1 cov=$METH/$1.CpG.CpG_report.merged_CpG_evidence.cov.gz
  [ -s "$OUT/tmp/$s.tsv.gz" ] && return 0
  if [ ! -s "$cov" ]; then
    wget -q -O "$cov.part" "$OUTWEB/methylation/$(basename "$cov")" && mv "$cov.part" "$cov" || { echo "$s: no coverage file" >&2; return 1; }
  fi
  zcat "$cov" | awk -F'\t' -v OFS='\t' -v m="$MIN_READS" '
    NR == FNR { snp[$1 FS $2] = 1; next }
    $5 + $6 >= m && !(($1 FS $2) in snp) && !(($1 FS $3) in snp) { print $1, $2 - 1, $5, $5 + $6, 1 }' <(zcat "$SNP_POSITIONS") - \
    | gzip > "$OUT/tmp/$s.tsv.gz.part" && mv "$OUT/tmp/$s.tsv.gz.part" "$OUT/tmp/$s.tsv.gz" && echo "$s: $(zcat "$OUT/tmp/$s.tsv.gz" | wc -l) CpGs"
}
export -f one
export METH OUT OUTWEB MIN_READS SNP_POSITIONS
echo $libs | tr ' ' '\n' | xargs -P "${SLURM_CPUS_PER_TASK:-4}" -I{} bash -c 'one {}' || exit 1
for s in $libs; do [ -s "$OUT/tmp/$s.tsv.gz" ] || { echo "missing $s"; exit 1; }; done

# ---- 2: CpGs in every library ---------------------------------------------------------
if [ ! -s "$OUT/tmp/common.tsv" ]; then
  for s in $libs; do zcat "$OUT/tmp/$s.tsv.gz" | cut -f1,2; done \
    | awk -F'\t' -v n="$n" '{ c[$1 FS $2]++ } END { for (k in c) if (c[k] == n) print k }' > "$OUT/tmp/common.tsv.part" \
    && mv "$OUT/tmp/common.tsv.part" "$OUT/tmp/common.tsv" || exit 1
fi
echo "CpGs with $MIN_READS+ reads in all $n libraries: $(wc -l < "$OUT/tmp/common.tsv")"
keep() {
  local s=$1
  zcat "$OUT/tmp/$s.tsv.gz" | awk -F'\t' 'NR == FNR { k[$1 FS $2] = 1; next } ($1 FS $2) in k' "$OUT/tmp/common.tsv" - \
    | gzip > "$OUT/$s.tsv.gz.part" && mv "$OUT/$s.tsv.gz.part" "$OUT/$s.tsv.gz"
}
export -f keep
echo $libs | tr ' ' '\n' | xargs -P 4 -I{} bash -c 'keep {}' || exit 1
for s in $libs; do [ -s "$OUT/$s.tsv.gz" ] || { echo "missing $s"; exit 1; }; done
rm -rf "$OUT/tmp"
touch "$OUT/all.done"
echo done
