#!/bin/bash
#SBATCH --job-name=21-insert-size
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=4:00:00
#SBATCH --array=1-18%9
#SBATCH --output=logs/%x_%A_%a.out
# Insert-size (fragment-length) distributions per library, to check whether
# G1, G2 and G6 differ in DNA fragmentation (a technical route to the
# overall methylation shift; see reports/results-summary.md, H1 caveat).
#
# Each array task streams one deduplicated BAM from gannet (no copy kept on
# Hyak) and keeps a histogram of |TLEN| for read 1 of properly paired,
# primary alignments (one count per fragment). Whole files are read, not a
# sample, so read order cannot bias the result.
#   sbatch --export=ALL,RELEASE=v2 code/21-insert-size.sh
# Summary across libraries (tables, figure, group tests), after all tasks:
#   sbatch --dependency=afterok:<jobid> --array=0 --export=ALL,RELEASE=v2 code/21-insert-size.sh
# Results go to gannet under output[/v2]/insert-size/.
set -uo pipefail
source code/00-config.sh
OUT=$WORK/insert-size
MAXLEN=${MAXLEN:-2000}   # fragments longer than this are counted in one bin, MAXLEN+1
mkdir -p "$OUT" logs
n=${SLURM_ARRAY_TASK_ID:-0}

if [ "$n" = 0 ]; then
  for s in $(all_samples); do [ -f "$OUT/$s.done" ] || { echo "$s not finished"; exit 1; }; done
  run Rscript code/21-insert-size.R "$SAMPLES" "$OUT" || exit 1
  to_gannet "insert-size/*.tsv" "insert-size/*.png" "insert-size/*.pdf" \
    || echo "push to gannet failed; results stay in $OUT"
  exit 0
fi

s=$(sample "$n")
[ -f "$OUT/$s.done" ] && { echo "$s already done"; exit 0; }
url=$OUTWEB/dedup/$s.deduplicated.bam
echo "$s: streaming $url"
tmp=$OUT/.$s.hist.tsv
# -f 0x42: proper pair + read 1; -F 0xF0C: unmapped, mate unmapped,
# secondary, QC fail, duplicate, supplementary
curl -sSf --retry 5 --retry-delay 30 "$url" \
  | run samtools view -f 0x42 -F 0xF0C - \
  | awk -v max="$MAXLEN" 'BEGIN{OFS="\t"} {t=$9<0?-$9:$9; if(t>max)t=max+1; h[t]++} END{print "insert_size","pairs"; for(k in h) print k,h[k]}' \
  | { read -r hdr; echo "$hdr"; sort -k1,1n; } > "$tmp"
rc=("${PIPESTATUS[@]}")
if [ "${rc[0]}" != 0 ] || [ "${rc[1]}" != 0 ] || [ "${rc[2]}" != 0 ]; then
  echo "$s: stream failed (curl ${rc[0]}, samtools ${rc[1]}, awk ${rc[2]})"; rm -f "$tmp"; exit 1
fi
[ "$(wc -l < "$tmp")" -gt 10 ] || { echo "$s: histogram nearly empty"; exit 1; }
mv "$tmp" "$OUT/$s.hist.tsv"
touch "$OUT/$s.done"
echo "$s: $(awk 'NR>1{s+=$2}END{print s}' "$OUT/$s.hist.tsv") fragments"
to_gannet "insert-size/$s.hist.tsv" || echo "push to gannet failed; histogram stays in $OUT"
