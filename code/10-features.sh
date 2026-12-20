#!/bin/bash
#SBATCH --job-name=10-features
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --nodes=1
#SBATCH --cpus-per-task=9
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=logs/%x_%j.out
# Methylated and total read counts per gene and per promoter, per library,
# as input for differential methylation on larger units than 1 kb windows
# (code/09-dss.sh with UNIT=gene or UNIT=promoter).
#
#   gene      the annotated gene span (all gene biotypes)
#   promoter  PROM_UP bp upstream to PROM_DOWN bp downstream of the gene
#             start, by strand (defaults 1000 and 200)
#
# The NCBI annotation for Ssal_v3.1 (GCF_905237065.1) is downloaded once to
# lab group storage next to the genome. Counts come from the strand-merged
# CpG coverage files; a CpG inside two overlapping features counts in both.
# Output on scrubbed: features/<unit>.features.tsv and
# features/<unit>/<library>.tsv.gz (unit, feature index, meth, total, cpgs).
#
# Polymorphic CpGs left out (as code/16-snp-mask.sh does for windows): give
# the SNP list; counts go to features-snpmask/ (feature tables are shared):
#   sbatch --export=ALL,RELEASE=v2,SNP_POSITIONS=/gscratch/srlab/$USER/project-ssal-ipn/snp-positions-run1.tsv.gz code/10-features.sh
# Then pass FEATURES_DIR=features-snpmask to code/09-dss.sh and 09b.
set -uo pipefail
source code/00-config.sh
GTF_URL=${GTF_URL:-https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/905/237/065/GCF_905237065.1_Ssal_v3.1/GCF_905237065.1_Ssal_v3.1_genomic.gtf.gz}
GTF=${GTF:-$GENOME_DIR/$(basename "$GTF_URL")}
PROM_UP=${PROM_UP:-1000}
PROM_DOWN=${PROM_DOWN:-200}
FEAT=$WORK/features
SNP_POSITIONS=${SNP_POSITIONS:-}
CNT=$FEAT                                  # where the counts go
if [ -n "$SNP_POSITIONS" ]; then
  [ -s "$SNP_POSITIONS" ] || { echo "no SNP list at $SNP_POSITIONS"; exit 1; }
  CNT=$WORK/features-snpmask
fi
mkdir -p "$FEAT/gene" "$FEAT/promoter" "$CNT/gene" "$CNT/promoter" logs

if [ ! -s "$GTF" ]; then
  wget -q -O "$GTF.part" "$GTF_URL" && gzip -t "$GTF.part" && mv "$GTF.part" "$GTF" \
    || { echo "could not download the annotation"; exit 1; }
fi

# ---- feature tables: index, feature_id, chr, start, end, strand, biotype, description
if [ ! -s "$FEAT/promoter.features.tsv" ]; then
  zcat "$GTF" | awk -F'\t' -v up="$PROM_UP" -v down="$PROM_DOWN" -v g="$FEAT/gene.features.tsv.part" -v p="$FEAT/promoter.features.tsv.part" '
    function attr(key,   m) { return match($9, key " \"[^\"]*\"") ? substr($9, RSTART + length(key) + 2, RLENGTH - length(key) - 3) : "" }
    BEGIN { OFS = "\t"; h = "index\tfeature_id\tchr\tstart\tend\tstrand\tbiotype\tdescription"; print h > g; print h > p }
    $3 == "gene" {
      n++; id = attr("gene_id"); bt = attr("gene_biotype"); d = attr("description")
      print n, id, $1, $4, $5, $7, bt, d > g
      if ($7 == "-") { s = $5 - down; e = $5 + up } else { s = $4 - up; e = $4 + down }
      if (s < 1) s = 1
      print n, id, $1, s, e, $7, bt, d > p
    }' && mv "$FEAT/gene.features.tsv.part" "$FEAT/gene.features.tsv" \
       && mv "$FEAT/promoter.features.tsv.part" "$FEAT/promoter.features.tsv" || exit 1
fi
echo "$(($(wc -l < "$FEAT/gene.features.tsv") - 1)) genes in the annotation"

# ---- counts per library and unit --------------------------------------------
count_one() {
  local s=$1 unit=$2 cov=$METH/$1.CpG.CpG_report.merged_CpG_evidence.cov.gz
  [ -f "$CNT/$unit/$s.done" ] && return 0
  if [ ! -s "$cov" ]; then
    wget -q -O "$cov.part" "$OUTWEB/methylation/$(basename "$cov")" \
      && mv "$cov.part" "$cov" || { echo "$s: no coverage file on scrubbed or gannet"; return 1; }
  fi
  # Features are indexed by 10 kb bin; the coverage file is in position
  # order, so the list of candidate features changes only when the bin does.
  # with a SNP list, drop CpGs whose C (start) or G (end) is a SNP position
  { if [ -n "$SNP_POSITIONS" ]; then
      zcat "$cov" | awk -F'\t' 'NR == FNR { snp[$1 FS $2] = 1; next } !(($1 FS $2) in snp) && !(($1 FS $3) in snp)' <(zcat "$SNP_POSITIONS") -
    else zcat "$cov"; fi; } | awk -F'\t' -v unit="$unit" -v B=10000 '
    BEGIN { OFS = "\t" }
    NR == FNR { if (FNR > 1) { fs[$1] = $4; fe[$1] = $5
                  for (b = int($4 / B); b <= int($5 / B); b++) bins[$3, b] = bins[$3, b] " " $1 } next }
    { k = $1 SUBSEP int($2 / B)
      if (k != last) { nc = split(bins[k], cand, " "); last = k }
      for (i = 1; i <= nc; i++) { f = cand[i]
        if ($2 >= fs[f] && $2 <= fe[f]) { m[f] += $5; t[f] += $5 + $6; n[f]++ } } }
    END { for (f in t) print unit, f, m[f], t[f], n[f] }' "$FEAT/$unit.features.tsv" - \
    | gzip > "$CNT/$unit/$s.tsv.gz.part" \
    && mv "$CNT/$unit/$s.tsv.gz.part" "$CNT/$unit/$s.tsv.gz" && touch "$CNT/$unit/$s.done" \
    && echo "$s $unit: counted"
}
export -f count_one
export METH FEAT CNT SNP_POSITIONS GANNET_WEB

for unit in gene promoter; do
  all_samples | xargs -P "${SLURM_CPUS_PER_TASK:-4}" -I{} bash -c "count_one {} $unit"
  for s in $(all_samples); do [ -f "$CNT/$unit/$s.done" ] || { echo "missing $unit counts for $s"; exit 1; }; done
  touch "$CNT/$unit.done"
done
to_gannet "features/*.features.tsv" || echo "push to gannet failed; feature tables stay in $FEAT"
