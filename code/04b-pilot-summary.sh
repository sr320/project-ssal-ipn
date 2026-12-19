#!/bin/bash
# Compare the two sequencing runs of one library after the v2 pilot:
#   sbatch --array=1 --export=ALL,RELEASE=v2,PER_RUN_DEDUP=1 code/04-trim-align-dedup.sh
#   RELEASE=v2 bash code/04b-pilot-summary.sh G1_HK1     # klone login node
# Needs no container. Reads the Bismark, deduplication and M-bias reports
# (from scrubbed, or from gannet output/v2/ if they have moved) and writes
# qc/pilot/<sample>.summary.tsv plus a short reading, pushed to gannet.
#
# The question it answers first: is run 2 the same libraries sequenced again?
# Duplicates found only when the runs are deduplicated together are pairs
# with the same fragment in both runs. For the same library these are PCR
# copies and their share grows with depth (a few percent here). For new
# libraries made from the same DNA they can only be coincidence, far below
# 1%. The answer decides DEDUP_MODE for the full run.
set -uo pipefail
source code/00-config.sh
s=${1:?usage: RELEASE=v2 bash code/04b-pilot-summary.sh <sample>}
[ "$RELEASE" = v2 ] || { echo "run with RELEASE=v2" >&2; exit 1; }
out=$QC/pilot; mkdir -p "$out" "$out/src"
get() {  # get <path under $WORK>: local copy, from scrubbed or gannet
  local f=$out/src/$(basename "$1")
  if [ -s "$WORK/$1" ]; then cp "$WORK/$1" "$f"; else wget -q -O "$f" "$OUTWEB/$1" || rm -f "$f"; fi
  [ -s "$f" ] && echo "$f"
}
num() { awk -F'\t' -v k="$1" 'index($1,k)==1{split($2,a," "); gsub(/[^0-9.]/,"",a[1]); s+=a[1]} END{print s+0}' "${@:2}"; }

tsv=$out/$s.summary.tsv
printf 'set\tpairs\tunique_pairs\tmapping_pct\tcpg_meth_pct\tchh_meth_pct\talignments\tdup_removed\tdup_pct\n' > "$tsv"
runs=(); for q in $SEQRUNS; do set_run "$q"; runs+=("$SEQRUN"); done
for R in "${runs[@]}" all; do
  if [ "$R" = all ]; then pat="$s."; name=$s; else pat="$s.$R"; name=$s.$R; fi
  reps=()
  for rr in "${runs[@]}"; do
    [ "$R" = all ] || [ "$R" = "$rr" ] || continue
    for k in $(seq -w 0 99); do f=$(get "bismark/$s.${rr}_1.chunk${k}_bismark_bt2_PE_report.txt") && reps+=("$f") || break; done
  done
  [ ${#reps[@]} -gt 0 ] || { echo "no Bismark reports for $name"; continue; }
  dr=$(get "dedup/$name.deduplication_report.txt") || { echo "no deduplication report for $name"; dr=/dev/null; }
  pairs=$(num "Sequence pairs analysed in total" "${reps[@]}")
  uniq=$(num "Number of paired-end alignments with a unique best hit" "${reps[@]}")
  mc=$(num "Total methylated C's in CpG context" "${reps[@]}");   uc=$(num "Total unmethylated C's in CpG context" "${reps[@]}")
  mh=$(num "Total methylated C's in CHH context" "${reps[@]}");   uh=$(num "Total unmethylated C's in CHH context" "${reps[@]}")
  aln=$(num "Total number of alignments analysed" "$dr");          rem=$(num "Total number duplicated alignments removed" "$dr")
  awk -v n="$R" -v p="$pairs" -v u="$uniq" -v mc="$mc" -v uc="$uc" -v mh="$mh" -v uh="$uh" -v a="$aln" -v r="$rem" 'BEGIN{
    printf "%s\t%d\t%d\t%.2f\t%.2f\t%.3f\t%d\t%d\t%.2f\n", n, p, u, (p?100*u/p:0), (mc+uc?100*mc/(mc+uc):0), (mh+uh?100*mh/(mh+uh):0), a, r, (a?100*r/a:0)}' >> "$tsv"
done
column -t -s$'\t' "$tsv"

# Duplicates across runs: removed jointly minus removed within each run.
awk -F'\t' 'NR>1{ if($1=="all"){A=$7; J=$8} else {W+=$8; n++} }
  END{ if(!A||n<2){print "\ncross-run duplicates: needs both per-run and joint reports"; exit}
       x=J-W; printf "\nduplicates removed: joint %d, within runs %d, across runs %d (%.2f%% of all alignments)\n", J, W, x, 100*x/A
       if (100*x/A >= 1) print "reading: many fragments appear in both runs -> the same libraries were sequenced again; keep DEDUP_MODE=joint"
       else if (100*x/A < 0.1) print "reading: almost no shared fragments -> separate libraries; use DEDUP_MODE=per-run"
       else print "reading: in between; look at the numbers before choosing DEDUP_MODE" }' "$tsv" | tee "$out/$s.reading.txt"

# M-bias by run: CpG methylation over read positions, R1 and R2.
echo; echo "CpG methylation (%) by read position, from the M-bias tables" | tee -a "$out/$s.reading.txt"
for R in "${runs[@]}"; do
  f=$(get "methylation/mbias/$s.$R.deduplicated.M-bias.txt") || { echo "no M-bias table for $R"; continue; }
  awk -v run="$R" '
    /^CpG context \(R[12]\)/{rd=substr($0,index($0,"(")+1,2); next}
    /context/{rd=""; next}
    rd!="" && $1~/^[0-9]+$/{b=($1<=3)?"1-3":($1<=9)?"4-9":($1<=20)?"10-20":($1<=100)?"21-100":"101-151"
      m[rd" "b]+=$2; u[rd" "b]+=$3}
    END{split("1-3 4-9 10-20 21-100 101-151",B," ")
      for(r=1;r<=2;r++){line=sprintf("%s R%d", run, r); for(i=1;i<=5;i++){k="R"r" "B[i]; line=line sprintf("  %s:%.1f", B[i], (m[k]+u[k])?100*m[k]/(m[k]+u[k]):0)}; print line}}' "$f"
done | tee -a "$out/$s.reading.txt"
to_gannet "qc/pilot/$s.summary.tsv" "qc/pilot/$s.reading.txt" || echo "push to gannet failed; summary stays in $out"
