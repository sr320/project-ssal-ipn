#!/bin/bash
#SBATCH --job-name=02b-multiqc
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=1:00:00
#SBATCH --output=logs/%x_%j.out
# MultiQC across libraries, for whichever FastQC sets exist (raw, trimmed),
# pushed to gannet so the dashboard can link to them. A job rather than a
# login-node command because the container does not start on login nodes.
# Re-run it whenever more libraries have finished.
set -uo pipefail
source code/00-config.sh
# SEQRUN=2 builds the run 2 raw report only (qc/multiqc-raw-HN00295877/ and
# qc/flowcell-lane-HN00295877.tsv):  sbatch --export=ALL,SEQRUN=2 code/02b-multiqc.sh
r=$RUN_SUFFIX
if ls "$QC"/fastqc-raw$r/*_fastqc.zip >/dev/null 2>&1; then
  run multiqc -q -f -o "$QC/multiqc-raw$r" -n multiqc_report.html --title "Raw reads, Macrogen $SEQRUN" "$QC/fastqc-raw$r"
  cat "$QC"/fastqc-raw$r/*.flowcell.tsv > "$QC/flowcell-lane$r.tsv"
  echo "flowcell and lane per library ($SEQRUN):"; cut -f2 "$QC/flowcell-lane$r.tsv" | sort | uniq -c
fi
if [ -z "$r" ] && ls "$QC"/fastqc-trimmed/*_fastqc.zip >/dev/null 2>&1; then
  run multiqc -q -f -o "$QC/multiqc-trimmed" "$QC/fastqc-trimmed" "$TRIM"
fi
to_gannet qc/multiqc-raw$r qc/flowcell-lane$r.tsv $([ -z "$r" ] && echo qc/multiqc-trimmed) \
  || echo "push to gannet failed; reports stay on scrubbed"
