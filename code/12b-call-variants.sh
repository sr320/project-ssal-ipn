#!/bin/bash
#SBATCH --job-name=12b-call
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=8:00:00
#SBATCH --array=1-10
#SBATCH --output=logs/%x_%A_%a.out
# Step 2 of genotyping from bisulfite reads: call variants across all
# libraries for one chromosome and one bisulfite strand per array task
# (5 chromosomes x 2 strands), from the strand BAMs of code/12-genotypes.sh.
# Keeps biallelic SNPs at reference bases that the strand can read: A and G
# for CT-strand reads, C and T for GA-strand reads. Output per task: one
# table of reference and alternate read counts per library,
# geno/calls/<chr>.<strand>.tsv.gz (chr pos ref alt, then ref,alt counts per
# library in sample-sheet order). Then run code/12-relatedness.R (the last
# task to finish does so when all tables exist).
set -uo pipefail
source code/00-config.sh
GENO=$WORK/geno
GENO_CHRS=(${GENO_CHRS:-NC_059442.1 NC_059443.1 NC_059444.1 NC_059445.1 NC_059446.1})
n=${SLURM_ARRAY_TASK_ID:-1}
chr=${GENO_CHRS[$(( (n - 1) / 2 ))]}
st=$([ $(( n % 2 )) = 1 ] && echo CT || echo GA)
keep=$([ "$st" = CT ] && echo 'REF="A" || REF="G"' || echo 'REF="C" || REF="T"')
mkdir -p "$GENO/calls" "$GENO/ref" logs
for s in $(all_samples); do [ -f "$GENO/bam/$s.done" ] || { echo "run code/12-genotypes.sh first ($s missing)"; exit 1; }; done

# uncompressed, indexed reference on scrubbed; one task builds it, the others wait
ref=$GENO/ref/Ssal_v3.1.fa
( flock 9
  if [ ! -s "$ref.fai" ]; then zcat "$GENOME_DIR"/*.fa.gz > "$ref.part" && mv "$ref.part" "$ref" && run samtools faidx "$ref"; fi
) 9> "$GENO/ref/.lock"
[ -s "$ref.fai" ] || { echo "no reference index"; exit 1; }

out=$GENO/calls/$chr.$st.tsv.gz
if [ ! -f "$out.done" ]; then
  all_samples | sed "s#.*#$GENO/bam/&.$st.bam#" > "$GENO/calls/$chr.$st.bams"
  run bcftools mpileup -f "$ref" -r "$chr" -b "$GENO/calls/$chr.$st.bams" -a AD -q 20 -Q 20 -d 500 -Ou 2> "$GENO/calls/$chr.$st.mpileup.log" \
    | run bcftools call -mv -Ou \
    | run bcftools view -v snps -m2 -M2 -i "QUAL>=30 && ($keep)" -Ou \
    | run bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' \
    | gzip > "$out.part" && mv "$out.part" "$out" && touch "$out.done" || { echo "$chr $st: calling failed"; exit 1; }
fi
echo "$chr $st: $(zcat "$out" | wc -l) SNPs"

# when every table exists, compute relatedness (first task to see that does it)
for c in "${GENO_CHRS[@]}"; do for t in CT GA; do [ -f "$GENO/calls/$c.$t.tsv.gz.done" ] || exit 0; done; done
( flock -n 9 || exit 0
  [ -f "$GENO/relatedness/done" ] && exit 0
  run Rscript code/12-relatedness.R "$SAMPLES" "$GENO/calls" "$GENO/relatedness" "$QC/sample-qc/sample-summary.tsv" && touch "$GENO/relatedness/done"
) 9> "$GENO/calls/.relatedness.lock"
to_gannet "geno/relatedness/*.tsv" "geno/relatedness/*.pdf" "geno/relatedness/*.png" || echo "push to gannet failed"
