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
#
# Whole genome (item B step 4, after `GENO_CHRS=all code/12-genotypes.sh`):
# 30 units, the 29 chromosomes NC_059442.1-NC_059470.1 and one unit with
# every other sequence (unplaced scaffolds, mitochondrion), times 2 strands.
# Tables for the five chromosomes already called are reused. Relatedness is
# not rerun; code/16-snp-mask.sh builds the CpG mask from these tables.
#   sbatch --array=1-60 --export=ALL,GENO_CHRS=all code/12b-call-variants.sh
set -uo pipefail
source code/00-config.sh
GENO=$WORK/geno
ALL=0; [ "${GENO_CHRS:-}" = all ] && ALL=1
if [ "$ALL" = 1 ]; then
  GENO_CHRS=($(seq 59442 59470 | sed 's/.*/NC_0&.1/') scaffolds); BAMDIR=$GENO/bam-all
else
  GENO_CHRS=(${GENO_CHRS:-NC_059442.1 NC_059443.1 NC_059444.1 NC_059445.1 NC_059446.1}); BAMDIR=$GENO/bam
fi
n=${SLURM_ARRAY_TASK_ID:-1}
[ "$n" -le $(( ${#GENO_CHRS[@]} * 2 )) ] || { echo "task $n: only ${#GENO_CHRS[@]} units x 2 strands"; exit 1; }
chr=${GENO_CHRS[$(( (n - 1) / 2 ))]}
st=$([ $(( n % 2 )) = 1 ] && echo CT || echo GA)
keep=$([ "$st" = CT ] && echo 'REF="A" || REF="G"' || echo 'REF="C" || REF="T"')
mkdir -p "$GENO/calls" "$GENO/ref" logs
for s in $(all_samples); do [ -f "$BAMDIR/$s.done" ] || { echo "run code/12-genotypes.sh first ($s missing in $BAMDIR)"; exit 1; }; done

# Uncompressed, indexed reference on scrubbed. Tasks start together on
# different nodes and file locks are not reliable across nodes here, so each
# task that finds no index builds its own copy under a unique name and moves
# it into place; the copies are identical, so whichever lands last is fine.
ref=$GENO/ref/Ssal_v3.1.fa
if [ ! -s "$ref.fai" ]; then
  tmp=$GENO/ref/.build.$(hostname).$$
  mkdir -p "$tmp" && zcat "$GENOME_DIR"/*.fa.gz > "$tmp/Ssal_v3.1.fa" && run samtools faidx "$tmp/Ssal_v3.1.fa" \
    && { [ -s "$ref.fai" ] || { mv "$tmp/Ssal_v3.1.fa" "$ref" && mv "$tmp/Ssal_v3.1.fa.fai" "$ref.fai"; }; }
  rm -rf "${tmp:?}"
fi
[ -s "$ref.fai" ] || { echo "no reference index"; exit 1; }

out=$GENO/calls/$chr.$st.tsv.gz
if [ ! -f "$out.done" ]; then
  all_samples | sed "s#.*#$BAMDIR/&.$st.bam#" > "$GENO/calls/$chr.$st.bams"
  region=(-r "$chr")
  if [ "$chr" = scaffolds ]; then          # every sequence that is not one of the 29 chromosomes
    awk -v OFS='\t' -v c="${GENO_CHRS[*]}" 'BEGIN { split(c, a, " "); for (i in a) k[a[i]] = 1 } !($1 in k) { print $1, 1, $2 }' \
      "$ref.fai" > "$GENO/calls/scaffolds.regions"
    region=(-R "$GENO/calls/scaffolds.regions")
  fi
  run bcftools mpileup -f "$ref" "${region[@]}" -b "$GENO/calls/$chr.$st.bams" -a AD -q 20 -Q 20 -d 500 -Ou 2> "$GENO/calls/$chr.$st.mpileup.log" \
    | run bcftools call -mv -Ou \
    | run bcftools view -v snps -m2 -M2 -i "QUAL>=30 && ($keep)" -Ou \
    | run bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' \
    | gzip > "$out.part" && mv "$out.part" "$out" && touch "$out.done" || { echo "$chr $st: calling failed"; exit 1; }
fi
echo "$chr $st: $(zcat "$out" | wc -l) SNPs"

# whole genome: no relatedness; say when the mask can be built
if [ "$ALL" = 1 ]; then
  for c in "${GENO_CHRS[@]}"; do for t in CT GA; do [ -f "$GENO/calls/$c.$t.tsv.gz.done" ] || exit 0; done; done
  echo "all ${#GENO_CHRS[@]} units called on both strands; next: sbatch code/16-snp-mask.sh"
  exit 0
fi

# when every table exists, compute relatedness (first task to see that does it)
for c in "${GENO_CHRS[@]}"; do for t in CT GA; do [ -f "$GENO/calls/$c.$t.tsv.gz.done" ] || exit 0; done; done
mkdir "$GENO/calls/.relatedness.lock.d" 2>/dev/null || exit 0     # mkdir is atomic: one task proceeds
if [ ! -f "$GENO/relatedness/done" ]; then
  run Rscript code/12-relatedness.R "$SAMPLES" "$GENO/calls" "$GENO/relatedness" "$QC/sample-qc/sample-summary.tsv" && touch "$GENO/relatedness/done"
fi
rmdir "$GENO/calls/.relatedness.lock.d"
to_gannet "geno/relatedness/*.tsv" "geno/relatedness/*.pdf" "geno/relatedness/*.png" || echo "push to gannet failed"
