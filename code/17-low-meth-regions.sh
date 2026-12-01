#!/bin/bash
#SBATCH --job-name=17-lmr
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=4:00:00
#SBATCH --output=logs/%x_%j.out
# Unmethylated and low-methylated regions (UMRs and LMRs) in the pooled
# reference head kidney methylome (item D of plan/additional-analyses.md;
# listed under "To complete" in reports/methylome-data-note.md).
#
#   1. From methylome/pooled-cpg.tsv.gz (code/14-pool-methylome.sh), keep CpGs
#      with MIN_READS or more reads in the reference pool (all libraries but
#      G1_HK5) and drop the polymorphic CpGs of code/16-snp-mask.sh.
#   2. code/17-low-meth-regions.R: segmentation in the manner of MethylSeekR
#      (Burger et al. 2013). Methylation is smoothed over each CpG and its two
#      neighbours; runs of CpGs below M_CUT are candidate regions; the minimum
#      number of CpGs per region is the smallest that keeps the false
#      discovery rate at or below FDR, estimated by shuffling methylation
#      among CpGs of the same chromosome. Regions with UMR_CPGS or more CpGs
#      are UMRs, the rest LMRs. Each region is placed against protein-coding
#      promoters, gene bodies and gene starts, and gets pooled methylation per
#      treatment group.
#   3. Results to gannet under output/methylome/regions/.
#
#   sbatch code/17-low-meth-regions.sh
#   sbatch --export=ALL,M_CUT=0.3 code/17-low-meth-regions.sh   (other settings below)
set -uo pipefail
source code/00-config.sh
MIN_READS=${MIN_READS:-10}
OUT=$WORK/methylome/regions
POOL=$WORK/methylome/pooled-cpg.tsv.gz
MASK=$WORK/geno/snp-mask/polymorphic-cpgs.tsv.gz
FEAT=$WORK/features
mkdir -p "$OUT" logs
[ -s "$FEAT/gene.features.tsv" ] && [ -s "$FEAT/promoter.features.tsv" ] || { echo "run code/10-features.sh first"; exit 1; }
for f in "$POOL" "$MASK"; do                     # fetch from gannet if scrubbed has lost them
  if [ ! -s "$f" ]; then
    rel=${f#$WORK/}
    wget -q -O "$f.part" "$GANNET_WEB/output/$rel" && mv "$f.part" "$f" || { echo "missing $rel on scrubbed and gannet"; exit 1; }
  fi
done

# 1. filtered CpGs: chr pos meth_ref total_ref meth_G1 total_G1 meth_G2 total_G2 meth_G6 total_G6
CPG=$OUT/cpgs-ref-masked.tsv.gz
if [ ! -f "$CPG.done" ]; then
  zcat "$POOL" | awk -F'\t' -v OFS='\t' -v min="$MIN_READS" -v mask="$MASK" '
    BEGIN { while (("zcat " mask | getline l) > 0) { split(l, a, "\t"); if (a[1] != "chr") skip[a[1] OFS a[2]] = 1 } }
    NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i
              n = split("meth_ref total_ref meth_G1 total_G1 meth_G2 total_G2 meth_G6 total_G6", want, " ")
              for (j = 1; j <= n; j++) if (!(want[j] in c)) { print "no column " want[j] > "/dev/stderr"; exit 1 }
              print "chr", "pos", "meth_ref", "total_ref", "meth_G1", "total_G1", "meth_G2", "total_G2", "meth_G6", "total_G6"; next }
    $c["total_ref"] >= min && !(($1 OFS $2) in skip) {
      print $1, $2, $c["meth_ref"], $c["total_ref"], $c["meth_G1"], $c["total_G1"], $c["meth_G2"], $c["total_G2"], $c["meth_G6"], $c["total_G6"] }' \
    | gzip > "$CPG.part" && mv "$CPG.part" "$CPG" && touch "$CPG.done" || { echo "filtering failed"; exit 1; }
fi
echo "CpGs kept: $(( $(zcat "$CPG" | wc -l) - 1 ))"

# 2. regions
if [ ! -f "$OUT/regions.done" ]; then
  run env M_CUT="${M_CUT:-0.5}" FDR="${FDR:-0.05}" MAX_GAP="${MAX_GAP:-1000}" UMR_CPGS="${UMR_CPGS:-30}" NPERM="${NPERM:-3}" \
    Rscript code/17-low-meth-regions.R "$CPG" "$FEAT" "$OUT" && touch "$OUT/regions.done" || exit 1
fi

# 3. to gannet (the filtered CpG table stays on scrubbed)
to_gannet "methylome/regions/*.tsv" "methylome/regions/*.tsv.gz" "methylome/regions/*.bed.gz" \
          "methylome/regions/*.pdf" "methylome/regions/*.png" || echo "push to gannet failed; results stay in $OUT"
