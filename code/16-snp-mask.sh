#!/bin/bash
#SBATCH --job-name=16-snp-mask
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --nodes=1
#SBATCH --cpus-per-task=9
#SBATCH --mem=64G
#SBATCH --time=4:00:00
#SBATCH --output=logs/%x_%j.out
# Mask polymorphic CpGs (item B step 4 of plan/additional-analyses.md).
#
# A SNP at the C or the G of a CpG reads as a methylation difference in
# bisulfite data: a C>T allele reads like an unmethylated C, and any other
# allele removes the CpG. Fish of the two genetic groups carry different
# alleles, and the groups are unevenly spread over treatments (G1 2 A / 4 B,
# G6 4 A / 2 B), so such CpGs can pass for treatment effects.
#
# Needs the whole-genome variant tables of code/12b-call-variants.sh
# (GENO_CHRS=all). Steps:
#   1. Every SNP position on either strand -> geno/snp-mask/snp-positions.tsv.gz.
#      A C-reference SNP is read from GA-strand reads, a G-reference SNP from
#      CT-strand reads, so together they cover both bases of every CpG.
#   2. Per library, the 1 kb windows of code/08-sample-qc.sh again, leaving
#      out every CpG whose C (start) or G (end) is a SNP position ->
#      qc/sample-qc/tiles-<TILE>-snpmask/, same format as tiles-<TILE>/.
#      Dropped CpGs and their reads -> geno/snp-mask/dropped/<sample>.tsv.gz.
#   3. code/16-snp-mask.R: per-library counts (CpGs and reads masked, and the
#      methylation of masked CpGs against the rest), the list of polymorphic
#      CpGs and of windows that hold them, and whether windows significant in
#      the earlier, unmasked DSS runs hold masked CpGs more often than tested
#      windows overall.
#   4. Tables go to gannet under output/geno/snp-mask/.
#
# Then the window test on the masked windows, the same model as the run
# adjusted for the global shift (perm-global-adj), real labels and 20 shuffles
# (task 0 of 09b is the real labels):
#   sbatch --array=1 --export="ALL,TILE_SUFFIX=-snpmask,RUN=snpmask-global-adj,EXCLUDE=G1_HK5,FORMULA=group + qc_cluster + sex_sdY + global_meth" code/09-dss.sh
#   sbatch --array=0-20 --export="ALL,TILE_SUFFIX=-snpmask,SET=snpmask-global-adj,FORMULA=group + qc_cluster + sex_sdY + global_meth" code/09b-dss-permute.sh
# Resumable: each step leaves a marker.
#
# v2 (both runs), as plan/preregistration-v2.md fixes: mask the run 1 SNP
# positions, kept in lab storage because scrubbed purges old files:
#   sbatch --export=ALL,RELEASE=v2,SNP_POSITIONS=/gscratch/srlab/$USER/project-ssal-ipn/snp-positions-run1.tsv.gz code/16-snp-mask.sh
set -uo pipefail
source code/00-config.sh
TILE=${TILE:-1000}
GENO=$WORK/geno
OUT=$GENO/snp-mask
TILES=$QC/sample-qc/tiles-$TILE-snpmask
UNITS=($(seq 59442 59470 | sed 's/.*/NC_0&.1/') scaffolds)
mkdir -p "$OUT/dropped" "$TILES" logs
SNP_POSITIONS=${SNP_POSITIONS:-}        # a finished SNP list (chr, pos) to use instead of step 1
if [ -n "$SNP_POSITIONS" ]; then
  [ -s "$SNP_POSITIONS" ] || { echo "no SNP list at $SNP_POSITIONS"; exit 1; }
else
  for c in "${UNITS[@]}"; do for t in CT GA; do
    [ -f "$GENO/calls/$c.$t.tsv.gz.done" ] || { echo "no variant table for $c $t; run code/12b-call-variants.sh with GENO_CHRS=all"; exit 1; }
  done; done
fi

# 1. SNP positions, both strands
SNPS=${SNP_POSITIONS:-$OUT/snp-positions.tsv.gz}
if [ ! -s "$SNPS" ]; then
  for c in "${UNITS[@]}"; do for t in CT GA; do zcat "$GENO/calls/$c.$t.tsv.gz" | cut -f1,2; done; done \
    | sort -u -k1,1 -k2,2n -S 8G -T "$OUT" | gzip > "$SNPS.part" && mv "$SNPS.part" "$SNPS" || { echo "SNP list failed"; exit 1; }
fi
echo "SNP positions: $(zcat "$SNPS" | wc -l)"

# 2. masked windows per library
tile_masked() {
  set -o pipefail               # not inherited by the bash -c that runs this
  local s=$1 cov=$METH/$1.CpG.CpG_report.merged_CpG_evidence.cov.gz
  [ -f "$TILES/$s.done" ] && return 0
  if [ ! -s "$cov" ]; then
    wget -q -O "$cov.part" "$OUTWEB/methylation/$(basename "$cov")" \
      && mv "$cov.part" "$cov" || { echo "$s: no coverage file on scrubbed or gannet"; return 1; }
  fi
  : > "$OUT/dropped/$s.tsv"    # exists even if nothing is masked
  # cov columns: chr start(C) end(G) pct meth unmeth
  # tiles out: chr window_start meth total cpgs; dropped out: chr start meth unmeth
  # stats: sample cpgs cpgs_masked reads reads_masked meth_reads meth_reads_masked
  zcat "$cov" | awk -v w="$TILE" -v s="$s" -v drop="$OUT/dropped/$s.tsv" -v stats="$OUT/dropped/$s.stats" '
    BEGIN { OFS = "\t" }
    NR == FNR { snp[$1 OFS $2] = 1; next }
    { r = $5 + $6; n++; reads += r; mr += $5 }
    (($1 OFS $2) in snp) || (($1 OFS $3) in snp) { print $1, $2, $5, $6 > drop; nm++; rm += r; mm += $5; next }
    { k = $1 OFS int(($2 - 1) / w) * w; m[k] += $5; t[k] += r; c[k]++ }
    END {
      for (k in t) print k, m[k], t[k], c[k]
      print "sample", "cpgs", "cpgs_masked", "reads", "reads_masked", "meth_reads", "meth_reads_masked" > stats
      print s, n, nm + 0, reads, rm + 0, mr, mm + 0 > stats
    }' <(zcat "$SNPS") - | gzip > "$TILES/$s.tsv.gz.part" \
    && gzip -f "$OUT/dropped/$s.tsv" \
    && mv "$TILES/$s.tsv.gz.part" "$TILES/$s.tsv.gz" && touch "$TILES/$s.done" \
    && echo "$s: masked windows written ($(cut -f3 "$OUT/dropped/$s.stats" | tail -1) CpGs masked)"
}
export -f tile_masked
export METH TILES TILE GANNET_WEB OUT SNPS

all_samples | xargs -P "${SLURM_CPUS_PER_TASK:-4}" -I{} bash -c 'tile_masked {}'
missing=0
for s in $(all_samples); do [ -f "$TILES/$s.done" ] || { echo "missing masked windows for $s"; missing=1; }; done
[ "$missing" = 0 ] || exit 1
touch "$TILES/all.done"

# 3. summary and comparison with the unmasked runs
if [ ! -f "$OUT/summary.done" ]; then
  run Rscript code/16-snp-mask.R "$OUT" "$WORK/dss" "$TILE" && touch "$OUT/summary.done" || exit 1
fi

# 4. to gannet (the per-library dropped CpGs stay on scrubbed)
to_gannet "geno/snp-mask/*.tsv" "geno/snp-mask/*.tsv.gz" || echo "push to gannet failed; results stay in $OUT"
