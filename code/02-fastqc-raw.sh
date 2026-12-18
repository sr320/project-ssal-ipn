#!/bin/bash
#SBATCH --job-name=02-fastqc-raw
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=1-00:00:00
#SBATCH --array=1-18
#SBATCH --output=logs/%x_%A_%a.out
# Raw read QC for one library: pull it from gannet, run FastQC, record the
# flowcell and lane, delete the reads. MultiQC across libraries is built by
# code/02b-multiqc.sh.
# Run 1 (default) writes qc/fastqc-raw/; run 2 reads gannet raw/HN00295877/
# and writes qc/fastqc-raw-HN00295877/:
#   sbatch --export=ALL,SEQRUN=2 code/02-fastqc-raw.sh
#   sbatch --export=ALL,SEQRUN=2 code/02b-multiqc.sh      # when all 18 are done
set -euo pipefail
source code/00-config.sh
s=$(sample "$SLURM_ARRAY_TASK_ID"); out=$QC/fastqc-raw$RUN_SUFFIX; mkdir -p "$out"
[ -f "$out/$s.done" ] && { echo "$s ($SEQRUN) already done"; exit 0; }
fetch_raw "$s"
run fastqc -t 2 -o "$out" "$RAW/${s}_1.fastq.gz" "$RAW/${s}_2.fastq.gz"
printf '%s\t%s\n' "$s" "$( (zcat "$RAW/${s}_1.fastq.gz" || true) | head -1 | cut -d: -f1-4)" > "$out/$s.flowcell.tsv"
touch "$out/$s.done"
drop_raw "$s"
to_gannet "qc/fastqc-raw$RUN_SUFFIX/${s}_*" "qc/fastqc-raw$RUN_SUFFIX/$s.flowcell.tsv" || echo "push to gannet failed; files stay on scrubbed"
