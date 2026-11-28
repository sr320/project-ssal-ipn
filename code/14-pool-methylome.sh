#!/bin/bash
#SBATCH --job-name=14-methylome
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=80G
#SBATCH --time=6:00:00
#SBATCH --output=logs/%x_%j.out
# Reference head kidney methylome from the pooled libraries (item D of
# plan/additional-analyses.md).
#
#   1. Sum methylated and total reads per CpG over libraries, for five pools:
#      all 18; ref = all but EXCLUDE (default G1_HK5); and each treatment
#      group (without EXCLUDE). One table, methylome/pooled-cpg.tsv.gz:
#      chr pos, then meth and total for all, ref, and each group.
#   2. In the same pass: coverage and methylation distribution per pool, and
#      bedGraph tracks (CpGs with MIN_TRACK or more reads) for ref and groups.
#   3. Methylation around gene starts (100 bp bins to 5 kb either side) and
#      along scaled gene bodies, protein-coding genes, ref pool.
#   4. code/14-methylome-summary.R: per-gene promoter and gene body
#      methylation, tables and plots.
# Needs the gene table from code/10-features.sh. Results go to gannet under
# output/methylome/. Each step leaves a marker; a requeued job continues.
set -uo pipefail
source code/00-config.sh
EXCLUDE=${EXCLUDE-G1_HK5}
MIN_TRACK=${MIN_TRACK:-5}
OUT=$WORK/methylome
FEAT=$WORK/features
T=${SLURM_CPUS_PER_TASK:-4}
mkdir -p "$OUT/tmp" logs
[ -s "$FEAT/gene.features.tsv" ] || { echo "run code/10-features.sh first"; exit 1; }
groups=$(awk -F'\t' 'NR>1{print $2}' "$SAMPLES" | sort -u | tr '\n' ' ')

# ---- 1 and 2: pool ------------------------------------------------------------
if [ ! -f "$OUT/pool.done" ]; then
  i=0; map=""
  for s in $(all_samples); do
    i=$((i + 1)); g=$(awk -F'\t' -v s="$s" '$1==s{print $2}' "$SAMPLES")
    x=0; case ",$EXCLUDE," in *",$s,"*) x=1 ;; esac
    map="$map$i:$g:$x "
  done
  i=0
  for s in $(all_samples); do
    i=$((i + 1)); cov=$METH/$s.CpG.CpG_report.merged_CpG_evidence.cov.gz
    [ -s "$cov" ] || wget -q -O "$cov" "$GANNET_WEB/output/methylation/$(basename "$cov")" || { echo "$s: no coverage file"; exit 1; }
    zcat "$cov" | awk -F'\t' -v OFS='\t' -v i="$i" '{print $1, $2, i, $5, $5 + $6}'
  done | LC_ALL=C sort -t "$(printf '\t')" -k1,1 -k2,2n -S 48G --parallel="$T" -T "$OUT/tmp" \
    | awk -F'\t' -v OFS='\t' -v map="$map" -v groups="$groups" -v out="$OUT" -v mt="$MIN_TRACK" '
    function flush(   p, pc, b, line) {
      if (key == "") return
      line = chr OFS pos
      for (p = 1; p <= np; p++) {
        line = line OFS m[p] + 0 OFS t[p] + 0
        if (t[p] > 0) { n1[p]++; sm[p] += m[p]; st[p] += t[p]
          if (t[p] >= 5) n5[p]++; if (t[p] >= 10) n10[p]++; if (t[p] >= 20) n20[p]++
          if (t[p] >= 10) { pc = 100 * m[p] / t[p]; b = int(pc / 5); if (b > 19) b = 19; h[p, b]++ }
          if (p > 1 && t[p] >= mt) printf "%s\t%d\t%d\t%.2f\n", chr, pos - 1, pos + 1, 100 * m[p] / t[p] | track[p] }
        m[p] = 0; t[p] = 0 }
      print line | table }
    BEGIN {
      n = split(map, a, " "); for (j = 1; j <= n; j++) { split(a[j], f, ":"); grp[f[1]] = f[2]; exc[f[1]] = f[3] }
      pool[1] = "all"; pool[2] = "ref"; np = 2; ng = split(groups, G, " ")
      for (j = 1; j <= ng; j++) { np++; pool[np] = G[j]; pidx[G[j]] = np }
      table = "gzip > " out "/pooled-cpg.tsv.gz.part"
      hdr = "chr" OFS "pos"; for (p = 1; p <= np; p++) { hdr = hdr OFS "meth_" pool[p] OFS "total_" pool[p]
        if (p > 1) track[p] = "gzip > " out "/" pool[p] ".CpG.bedGraph.gz.part" }
      print hdr | table }
    { k = $1 FS $2; if (k != key) { flush(); key = k; chr = $1; pos = $2 }
      m[1] += $4; t[1] += $5
      if (!exc[$3]) { m[2] += $4; t[2] += $5; p = pidx[grp[$3]]; m[p] += $4; t[p] += $5 } }
    END { flush()
      print "pool", "cpgs_with_reads", "cpgs_ge5", "cpgs_ge10", "cpgs_ge20", "mean_depth_covered", "methylation_pct" > (out "/coverage.tsv")
      for (p = 1; p <= np; p++) print pool[p], n1[p] + 0, n5[p] + 0, n10[p] + 0, n20[p] + 0, sprintf("%.2f", st[p] / n1[p]), sprintf("%.2f", 100 * sm[p] / st[p]) > (out "/coverage.tsv")
      print "pool", "bin_start_pct", "cpgs" > (out "/methylation-histogram.tsv")
      for (p = 1; p <= np; p++) for (b = 0; b < 20; b++) print pool[p], b * 5, h[p, b] + 0 > (out "/methylation-histogram.tsv") }' || exit 1
  for f in "$OUT"/*.part; do mv "$f" "${f%.part}"; done
  touch "$OUT/pool.done"
fi
cat "$OUT/coverage.tsv"

# ---- 3: profiles around gene starts and along gene bodies (ref pool) -----------
if [ ! -f "$OUT/profiles.done" ]; then
  zcat "$OUT/pooled-cpg.tsv.gz" | awk -F'\t' -v OFS='\t' -v B=10000 -v W=5000 -v out="$OUT" '
    NR == FNR { if (FNR > 1 && $7 == "protein_coding") { id = $1; fs[id] = $4; fe[id] = $5; sg[id] = ($6 == "-") ? -1 : 1
        tss[id] = ($6 == "-") ? $5 : $4
        for (b = int((tss[id] - W) / B); b <= int((tss[id] + W) / B); b++) tb[$3, b] = tb[$3, b] " " id
        if ($5 - $4 >= 2000) for (b = int($4 / B); b <= int($5 / B); b++) gb[$3, b] = gb[$3, b] " " id } next }
    FNR == 1 { next }
    $6 > 0 { k = $1 SUBSEP int($2 / B)
      if (k != last) { nt = split(tb[k], ct, " "); ngb = split(gb[k], cg, " "); last = k }
      for (i = 1; i <= nt; i++) { r = ($2 - tss[ct[i]]) * sg[ct[i]]
        if (r >= -W && r < W) { b = int((r + W) / 100); tm[b] += $5; tt[b] += $6; tn[b]++ } }
      for (i = 1; i <= ngb; i++) { id = cg[i]
        if ($2 >= fs[id] && $2 <= fe[id]) { fr = ($2 - fs[id]) / (fe[id] - fs[id]); if (sg[id] < 0) fr = 1 - fr
          b = int(fr * 50); if (b > 49) b = 49; gm[b] += $5; gt[b] += $6; gn[b]++ } } }
    END { print "position_bp", "methylation_pct", "cpgs", "reads" > (out "/profile-gene-start.tsv")
      for (b = 0; b < 2 * W / 100; b++) if (tt[b] > 0) print b * 100 - W + 50, sprintf("%.3f", 100 * tm[b] / tt[b]), tn[b], tt[b] > (out "/profile-gene-start.tsv")
      print "gene_body_pct", "methylation_pct", "cpgs", "reads" > (out "/profile-gene-body.tsv")
      for (b = 0; b < 50; b++) if (gt[b] > 0) print b * 2 + 1, sprintf("%.3f", 100 * gm[b] / gt[b]), gn[b], gt[b] > (out "/profile-gene-body.tsv") }' \
    "$FEAT/gene.features.tsv" - && touch "$OUT/profiles.done" || exit 1
fi

# ---- 4: gene-level summary and plots -------------------------------------------
run env EXCLUDE="$EXCLUDE" Rscript code/14-methylome-summary.R "$SAMPLES" "$FEAT" "$OUT" || exit 1
rm -rf "${OUT:?}/tmp"
to_gannet "methylome/*.tsv" "methylome/*.tsv.gz" "methylome/*.bedGraph.gz" "methylome/*.pdf" "methylome/*.png" \
  || echo "push to gannet failed; results stay in $OUT"
