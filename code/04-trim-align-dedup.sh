#!/bin/bash
#SBATCH --job-name=04-trim-align
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=160G
#SBATCH --time=3-00:00:00
#SBATCH --array=1-18%6
#SBATCH --output=logs/%x_%A_%a.out
# One library, end to end, streaming from gannet:
#   for each sequencing run: fetch raw reads -> trim -> FastQC -> split into
#   chunks; then Bismark per chunk -> deduplicate all chunks of all runs
#   together -> M-bias -> delete raw reads, trimmed reads and chunk BAMs.
#
# Runs: the original layout (RELEASE unset) is run 1 alone, with the file
# names it always had. RELEASE=v2 combines run 1 and run 2 (SEQRUNS="1 2"),
# works in $WORK/v2 and pushes to gannet output/v2/. Files of each run carry
# its order number (G1_HK1.HN00295877_1.chunk00...), so trimming and Bismark
# reports can be read by run.
#   sbatch --export=ALL,RELEASE=v2 code/04-trim-align-dedup.sh
# Pilot on one library, also deduplicating each run on its own (per-run BAMs
# and reports, to measure duplicates across runs and compare the runs):
#   sbatch --array=1 --export=ALL,RELEASE=v2,PER_RUN_DEDUP=1 code/04-trim-align-dedup.sh
#   bash code/04b-pilot-summary.sh G1_HK1      # then, on a login node
# Only the deduplicated BAM (a few GB) and the reports stay on scrubbed;
# code/05-extract.sh moves the BAM to gannet when it has been used.
#
# Built for ckpt, which stops and requeues jobs every 4-5 hours: each stage
# and each alignment chunk leaves a marker, so a requeued task picks up
# where it stopped and repeats at most one chunk. If a library keeps
# getting preempted, send it to a lab allocation (see code/00-config.sh):
#   sbatch --partition=cpu-g2-mem2x --array=7 code/04-trim-align-dedup.sh
#   sbatch --account=coenv --partition=compute --array=7 code/04-trim-align-dedup.sh
#   sbatch --account=coenv --partition=cpu-g2 --cpus-per-task=28 --array=7 code/04-trim-align-dedup.sh
#
# Settings (override with  sbatch --export=ALL,NAME=value ...):
#   CLIP    bp clipped from the R2 5' end and R1 3' end (adaptase tail).
#           15 cleared it in the earlier salmon WGBS project with this kit;
#           confirm against the raw FastQC per-base content plots.
#   MAXINS  maximum fragment length for a valid pair. Bismark's default of
#           500 discarded 10-17% of pairs in that project; 1000 kept them.
#   SUBSET  pilot mode: align only the first SUBSET pairs, print the mapping
#           efficiency, and stop. Use it to compare MAXINS values:
#             sbatch --array=1 --export=ALL,SUBSET=200000,MAXINS=500  code/04-trim-align-dedup.sh
#             sbatch --array=1 --export=ALL,SUBSET=200000,MAXINS=1000 code/04-trim-align-dedup.sh
#   CHUNK   read pairs per alignment chunk (default 10 million).
#   PARALLEL, P   Bismark instances and bowtie2 threads each (about
#           PARALLEL*2*P cores and 15-20 GB RAM per instance).
#   KEEP_TRIMMED=1   move the trimmed reads to gannet instead of deleting
#           them (they can be regenerated from the raw reads).
#   DEDUP_MODE   joint (default): one deduplication over every chunk of every
#           run, right when the runs are the same library put back on the
#           sequencer (PCR duplicates span runs). per-run: deduplicate each
#           run separately and concatenate, right if run 2 is new libraries
#           made from the same DNA.
#   PER_RUN_DEDUP=1   with joint, also deduplicate each run on its own and
#           keep those BAMs and M-bias tables (the pilot comparison).
set -euo pipefail
source code/00-config.sh
run1_only
s=$(sample "$SLURM_ARRAY_TASK_ID"); t=$SLURM_CPUS_PER_TASK
CLIP=${CLIP:-15}; MAXINS=${MAXINS:-1000}; CHUNK=${CHUNK:-10000000}
PARALLEL=${PARALLEL:-7}; P=${P:-2}; SUBSET=${SUBSET:-}
DEDUP_MODE=${DEDUP_MODE:-joint}; PER_RUN_DEDUP=${PER_RUN_DEDUP:-0}
case $DEDUP_MODE in joint|per-run) ;; *) echo "DEDUP_MODE must be joint or per-run" >&2; exit 1 ;; esac
if [ -z "$RELEASE" ] && { [ "$DEDUP_MODE" = per-run ] || [ "$PER_RUN_DEDUP" = 1 ]; }; then
  echo "per-run deduplication needs RELEASE=v2" >&2; exit 1
fi
mkdir -p "$TRIM" "$ALN" "$DEDUP" "$METH/mbias" "$QC/fastqc-trimmed"
[ -f "$DEDUP/$s.done" ] && [ -z "$SUBSET" ] && { echo "$s already finished"; exit 0; }
[ -f "$GENOME_DIR/index.done" ] || { echo "genome index not built (code/03-genome-index.sh)"; exit 1; }
echo "$s: runs $SEQRUNS, release ${RELEASE:-run1}, dedup $DEDUP_MODE$([ "$PER_RUN_DEDUP" = 1 ] && echo ' + per run')"

# File tag for the current run: none in the original layout (run 1 alone,
# names unchanged), .<order number> otherwise.
tag() { if [ -z "$RELEASE" ] && [ "$SEQRUNS" = 1 ]; then echo ""; else echo ".$SEQRUN"; fi; }
cdir=$TRIM/chunks-$s

for q in $SEQRUNS; do
  set_run "$q"; g=$(tag)
  r1=$TRIM/$s${g}_1.trimmed.fastq.gz; r2=$TRIM/$s${g}_2.trimmed.fastq.gz

  # 1. Fetch and trim.
  #    pass 1: Illumina adapters, 2-colour poly-G/quality trim (q20), clip R2 5' end
  #    pass 2: clip R1 3' end; drop pairs shorter than 20 bp
  if [ ! -f "$TRIM/$s$g.trim.done" ]; then
    fetch_raw "$s"
    cutadapt_run -j "$t" --interleaved \
      -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC \
      -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
      --nextseq-trim 20 -U "$CLIP" \
      "$RAW/${s}_1.fastq.gz" "$RAW/${s}_2.fastq.gz" 2> "$TRIM/$s$g.pass1.log" |
    cutadapt_run -j "$t" --interleaved -u "-$CLIP" -m 20 -o "$r1" -p "$r2" - \
      > "$TRIM/$s$g.pass2.log" 2>&1
    touch "$TRIM/$s$g.trim.done"
    drop_raw "$s"
  fi

  # Pilot: align a subset of the first run and stop.
  if [ -n "$SUBSET" ]; then
    out=$WORK/pilot/maxins$MAXINS; mkdir -p "$out"
    for r in 1 2; do
      (zcat "$TRIM/$s${g}_$r.trimmed.fastq.gz" || true) | head -n $((SUBSET * 4)) | gzip -1 > "$out/${s}_$r.pilot.fq.gz"
    done
    run bismark --genome "$GENOME_DIR" -1 "$out/${s}_1.pilot.fq.gz" -2 "$out/${s}_2.pilot.fq.gz" \
      --parallel 4 -p "$P" --maxins "$MAXINS" --temp_dir "$out/tmp-$s" -o "$out"
    grep -E "Mapping efficiency|C methylated in" "$out/${s}_1.pilot_bismark_bt2_PE_report.txt"
    exit 0
  fi

  # 2. FastQC on trimmed reads.
  if [ ! -f "$QC/fastqc-trimmed/$s$g.done" ]; then
    run fastqc -t 2 -o "$QC/fastqc-trimmed" "$r1" "$r2"
    touch "$QC/fastqc-trimmed/$s$g.done"
  fi

  # 3. Split into chunks of CHUNK pairs (R1 and R2 stay in step).
  if [ ! -f "$cdir/split$g.done" ]; then
    mkdir -p "$cdir"; rm -f "$cdir/$s${g}"_[12].chunk*.fq.gz
    for r in 1 2; do
      zcat "$TRIM/$s${g}_$r.trimmed.fastq.gz" |
        split -l $((CHUNK * 4)) -d -a 2 --additional-suffix=.fq --filter='gzip -1 > $FILE.gz' - "$cdir/$s${g}_$r.chunk"
    done
    touch "$cdir/split$g.done"
  fi
done

# 4. Align each chunk of each run (directional, paired-end). Bismark names
#    its output after the chunk: <chunk>_bismark_bt2_pe.bam and _PE_report.txt.
for c1 in "$cdir/$s"*_1.chunk*.fq.gz; do
  k=$(basename "$c1" .fq.gz)                 # e.g. G1_HK1.HN00295877_1.chunk03
  mark=$ALN/${k/_1.chunk/.chunk}.done        # e.g. G1_HK1.HN00295877.chunk03.done
  [ -f "$mark" ] && continue
  run bismark --genome "$GENOME_DIR" -1 "$c1" -2 "${c1/_1.chunk/_2.chunk}" \
    --parallel "$PARALLEL" -p "$P" --maxins "$MAXINS" \
    --temp_dir "$ALN/tmp-$s" -o "$ALN"
  rm -rf "${ALN:?}/tmp-$s"
  touch "$mark"
done

# 5. Remove PCR duplicates. dedup <name> <bam>...: one deduplicate_bismark
#    call over the given chunk BAMs, written to $DEDUP/<name>.deduplicated.bam
#    and <name>.deduplication_report.txt.
dedup() {
  local name=$1; shift
  [ -f "$DEDUP/$name.dedup.done" ] && return 0
  local ddir=$DEDUP/tmp-$name; rm -rf "${ddir:?}"; mkdir -p "$ddir"
  run deduplicate_bismark --paired --bam --multiple --output_dir "$ddir" "$@"
  mv "$ddir"/*deduplicated.bam "$DEDUP/$name.deduplicated.bam"
  mv "$ddir"/*deduplication_report.txt "$DEDUP/$name.deduplication_report.txt"
  rmdir "$ddir"; touch "$DEDUP/$name.dedup.done"
}
run_bams() { ls "$ALN/$s.$1"_1.chunk*_bismark_bt2_pe.bam; }   # chunk BAMs of one tagged run
all_bams=("$ALN/$s"[._]*chunk*_bismark_bt2_pe.bam)
if [ "$DEDUP_MODE" = per-run ] || [ "$PER_RUN_DEDUP" = 1 ]; then
  for q in $SEQRUNS; do set_run "$q"; dedup "$s.$SEQRUN" $(run_bams "$SEQRUN"); done
fi
if [ "$DEDUP_MODE" = joint ]; then
  dedup "$s" "${all_bams[@]}"
else
  # Concatenate the per-run BAMs (pairs stay adjacent, as the extractor needs).
  per=(); for q in $SEQRUNS; do set_run "$q"; per+=("$DEDUP/$s.$SEQRUN.deduplicated.bam"); done
  run samtools cat -o "$DEDUP/$s.deduplicated.bam" "${per[@]}"
  for q in $SEQRUNS; do set_run "$q"; echo "== $SEQRUN"; cat "$DEDUP/$s.$SEQRUN.deduplication_report.txt"; done \
    > "$DEDUP/$s.deduplication_report.txt"
  [ "$PER_RUN_DEDUP" = 1 ] || rm -f "${per[@]}"   # the combined BAM holds the same reads
fi

# 6. M-bias table (methylation by read position), to choose the ignore
#    settings for code/05-extract.sh. With per-run BAMs, one table per run too.
mb=("$DEDUP/$s.deduplicated.bam")
[ "$PER_RUN_DEDUP" = 1 ] && for q in $SEQRUNS; do set_run "$q"; mb+=("$DEDUP/$s.$SEQRUN.deduplicated.bam"); done
for b in "${mb[@]}"; do
  n=$(basename "$b" .bam)
  [ -f "$METH/mbias/$n.mbias.done" ] && continue
  run bismark_methylation_extractor --mbias_only --paired-end --no_overlap \
    --parallel $((t / 3)) -o "$METH/mbias" "$b"
  touch "$METH/mbias/$n.mbias.done"
done

# 7. Finished: push the small files to gannet, drop the bulky intermediates.
#    Per-run BAMs (pilot) are moved to gannet; the combined BAM stays for 05.
touch "$DEDUP/$s.done"
rm -rf "${cdir:?}" "${all_bams[@]}"
to_gannet "qc/fastqc-trimmed/$s[._]*_fastqc.*" "trim/$s*.pass?.log" "bismark/$s[._]*_PE_report.txt" \
          "dedup/$s*.deduplication_report.txt" "methylation/mbias/$s.*M-bias.txt" \
  || echo "push to gannet failed; reports stay on scrubbed"
if [ "$PER_RUN_DEDUP" = 1 ]; then
  to_gannet --move "dedup/$s.HN*.deduplicated.bam" || echo "per-run BAMs stay on scrubbed"
fi
for q in $SEQRUNS; do
  set_run "$q"; g=$(tag)
  if [ "${KEEP_TRIMMED:-0}" = 1 ] && to_gannet --move "trim/$s${g}_?.trimmed.fastq.gz"; then
    echo "trimmed reads ($SEQRUN) moved to gannet"
  else
    rm -f "$TRIM/$s${g}"_[12].trimmed.fastq.gz
  fi
done
echo "$s finished $(date)"
