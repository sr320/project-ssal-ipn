# Shared settings for every Hyak (klone) job. Sourced, not run.
# Submit all jobs from the repository root:  sbatch code/NN-name.sh
#
# Where jobs run. Scripts default to the checkpoint partition. If ckpt is
# not enough (a library keeps getting preempted, or the queue is slow),
# resubmit with one of the lab's own allocations, which are not preempted:
#   sbatch --account=srlab --partition=cpu-g2-mem2x ...   (all of it)
#   sbatch --account=coenv --partition=compute ...
#   sbatch --account=coenv --partition=cpu-g2 ...          (up to 28 CPUs)
# Command-line options override the #SBATCH lines in the script.
#
# Layout: gannet holds the data, Hyak only computes.
#   - Raw reads are staged on gannet. Each job pulls the one library it
#     needs over https, works on scrubbed, and deletes the reads afterwards.
#   - Finished files are pushed back to gannet with rsync, and files that
#     are no longer needed on Hyak are removed there once the push succeeds.
#   - The dashboard links to the files on gannet.

# --- gannet project directory: /volume1/v1_web/project-ssal-ipn ------------
# It will hold  raw/  (the 36 FASTQ files) and  output/  (results).
# Web address of that directory (read by Hyak jobs and the dashboard):
GANNET_WEB=${GANNET_WEB:-https://gannet.fish.washington.edu/v1_web/project-ssal-ipn}
# The same directory as an rsync/ssh destination:
GANNET_SSH=${GANNET_SSH:-$USER@gannet.fish.washington.edu:/volume1/v1_web/project-ssal-ipn}
# ---------------------------------------------------------------------------

REPO=${SLURM_SUBMIT_DIR:-$(pwd)}

# Core files that must persist (genome index, extra tools) live in the lab's
# group storage, which is not scrubbed. It is shared by the lab, so only
# long-lived files go here (the index is ~20 GB).
CORE=${CORE:-/gscratch/srlab/$USER/project-ssal-ipn}

# Scratch space for everything transient; files are deleted 30 days after
# creation. Arrays are throttled (6 libraries at a time) to limit how much
# sits here at once; finished files move to gannet.
WORK=${WORK:-/gscratch/scrubbed/$USER/project-ssal-ipn}

# Release: which data set a step works on.
#   (unset)  run 1 alone, the original layout: work in $WORK, results in
#            gannet output/. Every result up to 2026-12-18 is in this layout.
#   v2       both runs combined: work in $WORK/v2, results in gannet
#            output/v2/, so nothing from run 1 is overwritten.
#            Pick it with  --export=ALL,RELEASE=v2
RELEASE=${RELEASE:-}
case $RELEASE in
  "") OUT_DIR=output ;;
  v2) WORK=$WORK/v2; OUT_DIR=output/v2 ;;
  *)  echo "unknown RELEASE=$RELEASE (leave unset, or v2)" >&2; return 1 2>/dev/null || exit 1 ;;
esac
OUTWEB=$GANNET_WEB/$OUT_DIR        # results on gannet, as read over https
TRIM=$WORK/trim                    # reads transient; logs kept
ALN=$WORK/bismark                  # chunk BAMs transient; reports kept
DEDUP=$WORK/dedup                  # deduplicated BAMs, until extraction
METH=$WORK/methylation             # per-library methylation calls
QC=$WORK/qc
GENOME_DIR=${GENOME_DIR:-$CORE/genome}   # Ssal_v3.1.fa.gz + Bisulfite_Genome/

SAMPLES=$REPO/data/samples.tsv
# Sequencing run (Macrogen order). Both runs hold the same 36 file names, so
# run 2 sits in its own folder on gannet and on scrubbed, and its QC goes to
# folders ending in -HN00295877. Pick it with  --export=ALL,SEQRUN=2
#   1  HN00292532  delivered 2026-11-26  gannet raw/              (default)
#   2  HN00295877  delivered 2026-12-15  gannet raw/HN00295877/
# set_run <1|2>: point fetch_raw, drop_raw and the QC folders at one run.
set_run() {
  case $1 in
    1|HN00292532) SEQRUN=HN00292532; RUN_SUFFIX=""; RAW_SUB=""
                  LINKS=$REPO/20261126_HN00292532_WGB_Report/assets/spgs/HN00292532_18samples_md5sum_DownloadLink.txt ;;
    2|HN00295877) SEQRUN=HN00295877; RUN_SUFFIX="-HN00295877"; RAW_SUB="HN00295877/"
                  LINKS=$REPO/20261215_HN00295877_WGB_Report/assets/spgs/HN00295877_18samples_md5sum_DownloadLink.txt ;;
    *) echo "unknown sequencing run $1 (use 1 or 2)" >&2; return 1 ;;
  esac
  RAW=$WORK/raw${RUN_SUFFIX:+/$SEQRUN}   # transient, one library per job
}
SEQRUN=${SEQRUN:-1}
set_run "$SEQRUN" || { return 1 2>/dev/null || exit 1; }
# Runs that alignment (04) combines for each library: run 1 alone in the
# original layout, both runs in v2. Override with SEQRUNS="2" for a test.
if [ "$RELEASE" = v2 ]; then SEQRUNS=${SEQRUNS:-"1 2"}; else SEQRUNS=${SEQRUNS:-1}; fi
# The original layout holds run 1 results only; steps from alignment on
# (04, 05) refuse run 2 there, so they cannot overwrite run 1 files.
run1_only() {
  [ -n "$RELEASE" ] && return 0
  [ "$SEQRUN" = HN00292532 ] && [ "$SEQRUNS" = 1 ] && return 0
  echo "run 2 without RELEASE=v2 would overwrite run 1 results; use --export=ALL,RELEASE=v2" >&2; exit 1
}
GENOME_URL=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/905/237/065/GCF_905237065.1_Ssal_v3.1/GCF_905237065.1_Ssal_v3.1_genomic.fna.gz

# Lab bioinformatics container (newest build unless SIF is set).
SIF=${SIF:-$(ls -t /gscratch/srlab/containers/srlab-*bioinformatics-container*.sif 2>/dev/null | head -1)}
run() {  # run a program inside the container
  apptainer exec --bind /mmfs1/home/ --bind /mmfs1/gscratch/ --bind /gscratch/ "$SIF" "$@"
}

# cutadapt is not in the lab container; code/00-install-cutadapt.sh puts it
# in $CORE/tools/cutadapt and this runs it with the container's Python.
cutadapt_run() {
  if [ -f "$CORE/tools/cutadapt/PYTHON" ]; then
    run env PYTHONPATH="$CORE/tools/cutadapt" "$(cat "$CORE/tools/cutadapt/PYTHON")" -m cutadapt "$@"
  else
    run cutadapt "$@"
  fi
}

# Sample name for an array task (1-18), or all sample names.
sample() { awk -v n="$1" 'NR==n+1{print $1}' "$SAMPLES"; }
all_samples() { awk 'NR>1{print $1}' "$SAMPLES"; }

# Pull both FASTQ files of one library from gannet into $RAW and check them
# against Macrogen's md5sums. Resumes partial files; skips verified ones.
# RAW_SOURCE=macrogen fetches from the Macrogen links instead (for a pilot
# before gannet is set up; run 1 links expired about 2026-12-10, run 2
# links expire about 2026-12-29).
fetch_raw() {
  local s=$1 r f want url
  mkdir -p "$RAW"
  for r in 1 2; do
    f=${s}_$r.fastq.gz
    [ -f "$RAW/$f.ok" ] && [ -s "$RAW/$f" ] && continue
    want=$(tr -d '\r' < "$LINKS" | awk -F'\t' -v f="$f" '$1==f{print $3}')
    url=$GANNET_WEB/raw/$RAW_SUB$f
    [ "${RAW_SOURCE:-gannet}" = macrogen ] && url=$(tr -d '\r' < "$LINKS" | awk -F'\t' -v f="$f" '$1==f{print $4}')
    wget --continue --tries=5 --no-verbose -O "$RAW/$f" "$url" || return 1
    if [ "$(md5sum "$RAW/$f" | cut -d' ' -f1)" = "$want" ]; then
      touch "$RAW/$f.ok"
    else
      echo "md5 mismatch for $f; removing it" >&2; rm -f "${RAW:?}/$f"; return 1
    fi
  done
}
drop_raw() { rm -f "${RAW:?}/${1:?}"_[12].fastq.gz "${RAW:?}/${1:?}"_[12].fastq.gz.ok; }

# Push files to gannet, keeping their path relative to $WORK under
# $OUT_DIR (output/, or output/v2/ in RELEASE=v2).
#   to_gannet [--move] <path or glob relative to $WORK> ...
# --move deletes each file on Hyak after it has transferred. Patterns that
# match nothing are skipped. Inside jobs this runs without a password prompt
# (GANNET_BATCH=1), so it needs an ssh key for gannet; if the push fails the
# files stay on scrubbed and code/07-archive-to-gannet.sh picks them up.
GANNET_BATCH=${GANNET_BATCH:-1}
to_gannet() {
  local opts=(--archive --relative) files=() p q
  [ "${1:-}" = --move ] && { opts+=(--remove-source-files); shift; }
  [ "$GANNET_BATCH" = 1 ] && opts+=(-e "ssh -o BatchMode=yes -o ConnectTimeout=30")
  cd "$WORK" || return 1
  for p in "$@"; do for q in $p; do [ -e "$q" ] && files+=("./$q"); done; done   # $p unquoted: expand globs here
  [ ${#files[@]} -eq 0 ] && { cd "$OLDPWD"; return 0; }
  rsync "${opts[@]}" "${files[@]}" "$GANNET_SSH/$OUT_DIR/"
  local rc=$?; cd "$OLDPWD"; return $rc
}

# Archive one library once its methylation extraction is done. The merged
# CpG coverage file stays on Hyak as well (differential methylation reads
# it); the deduplicated BAM and the other large outputs move to gannet.
archive_sample() {
  local s=$1
  [ -f "$METH/$s.done" ] || { echo "$s: extraction not finished, nothing archived"; return 0; }
  [ -f "$METH/$s.archived" ] && return 0
  to_gannet methylation/$s.CpG.*merged_CpG_evidence.cov.gz methylation/$s.coverage*.tsv \
            methylation/$s.deduplicated*report.txt methylation/$s.deduplicated.M-bias.txt \
            methylation/mbias/$s.* dedup/$s.deduplication_report.txt \
            "bismark/$s[._]*_PE_report.txt" "trim/$s*.pass?.log" &&
  to_gannet --move dedup/$s.deduplicated.bam \
            methylation/$s.deduplicated.CpG_report.txt.gz methylation/$s.CpG.CpG_report.txt.gz \
            methylation/$s.deduplicated.bismark.cov.gz methylation/$s.deduplicated.bedGraph.gz \
            methylation/*_context_$s.deduplicated.txt.gz &&
  touch "$METH/$s.archived" && echo "$s archived to gannet"
}

module load apptainer 2>/dev/null || true
mkdir -p "$WORK" "$CORE"
