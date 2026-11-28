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
set -uo pipefail
source code/00-config.sh
s=$(sample "${SLURM_ARRAY_TASK_ID:-1}")
GENO=$WORK/geno
GENO_CHRS=${GENO_CHRS:-NC_059442.1 NC_059443.1 NC_059444.1 NC_059445.1 NC_059446.1}
T=${SLURM_CPUS_PER_TASK:-4}
mkdir -p "$GENO/bam" "$GENO/tmp" logs
[ -f "$GENO/bam/$s.done" ] && { echo "$s already done"; exit 0; }

bam=$GENO/tmp/$s.deduplicated.bam
if [ ! -f "$bam.ok" ]; then
  wget -q -c -O "$bam" "$GANNET_WEB/output/dedup/$s.deduplicated.bam" && run samtools quickcheck "$bam" && touch "$bam.ok" \
    || { echo "$s: could not fetch the BAM from gannet"; exit 1; }
fi

# rname=~"^(a|b|c)$"; the dots are left as regex wildcards, which is harmless here
re="^($(echo $GENO_CHRS | sed 's/ /|/g'))\$"
for st in CT GA; do
  run samtools view -@ "$T" -u -q 20 -e "[XG]==\"$st\" && rname=~\"$re\"" "$bam" \
    | run samtools sort -@ "$T" -m 2G -T "$GENO/tmp/$s.$st" -o "$GENO/bam/$s.$st.bam.part" - \
    && mv "$GENO/bam/$s.$st.bam.part" "$GENO/bam/$s.$st.bam" && run samtools index "$GENO/bam/$s.$st.bam" \
    || { echo "$s: $st strand BAM failed"; exit 1; }
  echo "$s $st: $(run samtools view -c "$GENO/bam/$s.$st.bam") reads"
done
touch "$GENO/bam/$s.done"
rm -f "${bam:?}" "$bam.ok"
