#!/bin/bash
# Summary of the run 1 vs run 2 agreement checks, once code/18-run-agreement.sh
# has finished every library. The last array task runs this itself; to run
# it by hand (it needs the container, so not on the login node):
#   sbatch --account=srlab --partition=ckpt-all --cpus-per-task=2 --mem=32G \
#     --time=2:00:00 --output=logs/18-agree-summary_%j.out code/18-run-agreement-summary.sh
# Writes agree/summary/ and pushes it to gannet output/v2/qc/agreement/.
set -uo pipefail
export RELEASE=v2
source code/00-config.sh
A=$WORK/agree
for s in $(all_samples); do [ -f "$A/$s/done" ] || { echo "$s not finished; summary waits for the last library"; exit 0; }; done
mkdir "$A/.summary.lock.d" 2>/dev/null || { echo "summary already running"; exit 0; }
trap 'rmdir "$A/.summary.lock.d"' EXIT
if [ ! -f "$A/summary/done" ]; then
  run Rscript code/18-run-agreement.R "$SAMPLES" "$A" "$A/summary" && touch "$A/summary/done" || { echo "summary failed"; exit 1; }
fi
cat "$A/summary/reading.txt"
# gannet layout: output/v2/qc/agreement/ (to_gannet keeps paths relative to $WORK)
mkdir -p "$WORK/qc/agreement" && cp "$A"/summary/*.tsv "$A"/summary/*.txt "$A"/summary/*.png "$WORK/qc/agreement/" 2>/dev/null
to_gannet "qc/agreement/*" || echo "push to gannet failed"
