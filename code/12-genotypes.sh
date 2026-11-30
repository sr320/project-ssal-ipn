#!/bin/bash
#SBATCH --job-name=12-genotypes
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=6:00:00
#SBATCH --array=1-18%6
#SBATCH --output=logs/%x_%A_%a.out
# Step 1 of genotyping from bisulfite reads (item B of
# plan/additional-analyses.md): per library, fetch the deduplicated BAM from
# gannet and write two small coordinate-sorted BAMs for the chromosomes in
# GENO_CHRS, one per bisulfite strand.
#
# Why two: bisulfite conversion makes C read as T on reads from the original
# top strand (Bismark tag XG:Z:CT) and G read as A on reads from the bottom
# strand (XG:Z:GA). A C/T variant can therefore only be read from GA-strand
# reads and a G/A variant only from CT-strand reads. code/12b-call-variants.sh
# calls variants in each set and keeps only the reference bases that set can
# read.
#
# The full BAM (about 6 GB) is deleted when the task is done. Resumable.
#
# Whole genome (for the polymorphic-CpG mask, item B step 4): GENO_CHRS=all
# keeps every chromosome and scaffold and writes to geno/bam-all/, leaving
# the five-chromosome BAMs and their markers alone. The two strand BAMs come
# to about 5-6 GB per fish, so about 100 GB on scrubbed for all 18:
#   sbatch --export=ALL,GENO_CHRS=all code/12-genotypes.sh
set -uo pipefail
source code/00-config.sh
s=$(sample "${SLURM_ARRAY_TASK_ID:-1}")
GENO=$WORK/geno
GENO_CHRS=${GENO_CHRS:-NC_059442.1 NC_059443.1 NC_059444.1 NC_059445.1 NC_059446.1}
T=${SLURM_CPUS_PER_TASK:-4}
if [ "$GENO_CHRS" = all ]; then BAMDIR=$GENO/bam-all; else BAMDIR=$GENO/bam; fi
mkdir -p "$BAMDIR" "$GENO/tmp" logs
[ -f "$BAMDIR/$s.done" ] && { echo "$s already done"; exit 0; }

bam=$GENO/tmp/$s.deduplicated.bam
if [ ! -f "$bam.ok" ]; then
  wget -q -c -O "$bam" "$GANNET_WEB/output/dedup/$s.deduplicated.bam" && run samtools quickcheck "$bam" && touch "$bam.ok" \
    || { echo "$s: could not fetch the BAM from gannet"; exit 1; }
fi

# rname=~"^(a|b|c)$"; the dots are left as regex wildcards, which is harmless here
re="^($(echo $GENO_CHRS | sed 's/ /|/g'))\$"
for st in CT GA; do
  filter="[XG]==\"$st\""
  [ "$GENO_CHRS" = all ] || filter="$filter && rname=~\"$re\""
  run samtools view -@ "$T" -u -q 20 -e "$filter" "$bam" \
    | run samtools sort -@ "$T" -m 2G -T "$GENO/tmp/$s.$st" -o "$BAMDIR/$s.$st.bam.part" - \
    && mv "$BAMDIR/$s.$st.bam.part" "$BAMDIR/$s.$st.bam" && run samtools index "$BAMDIR/$s.$st.bam" \
    || { echo "$s: $st strand BAM failed"; exit 1; }
  echo "$s $st: $(run samtools view -c "$BAMDIR/$s.$st.bam") reads"
done
touch "$BAMDIR/$s.done"
rm -f "${bam:?}" "$bam.ok"
