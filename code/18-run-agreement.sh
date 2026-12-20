#!/bin/bash
#SBATCH --job-name=18-agree
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=40G
#SBATCH --time=12:00:00
#SBATCH --array=1-18%8
#SBATCH --output=logs/%x_%A_%a.out
# Run 1 vs run 2 agreement per library (plan/integrate-HN00295877.md, step 3
# and section 7 item 1). Each library was sequenced twice by Macrogen
# (HN00292532 and HN00295877); v2 combines both runs. This splits each
# library's combined, jointly deduplicated BAM back into its two runs by the
# instrument in the read name, on the five chromosomes used for genotyping
# (GENO_CHRS, about a sixth of the genome), and from each run separately:
#
#   - methylation calls (Bismark extractor, same settings as code/05-extract.sh)
#     -> agree/<s>/run{1,2}.cov.gz: per-CpG agreement between the runs, and
#        whether the low methylation of G1_HK5 is in both runs;
#   - read counts per allele at the run 1 SNPs (geno/calls from
#     code/12b-call-variants.sh, both bisulfite strands)
#     -> agree/<s>/geno.{CT,GA}.tsv.gz: identity, i.e. run 2 of each library
#        should match run 1 of the same library better than any other.
#
# Needs RELEASE=v2 (set here) and the run 1 SNP tables of
# code/12b-call-variants.sh. Scrubbed purges old files, so the tables for the
# five chromosomes are kept in lab storage, $CORE/geno-calls-run1/ (copied
# there 2026-12-20); the indexed reference is rebuilt on scrubbed if purged. Resumable: each step leaves a marker. The last task to finish
# runs code/18-run-agreement.R over all libraries and pushes the summary to
# gannet output/v2/qc/agreement/.
#   sbatch code/18-run-agreement.sh
#   sbatch --account=coenv --partition=cpu-g2 --array=5 code/18-run-agreement.sh
set -uo pipefail
export RELEASE=v2
source code/00-config.sh
s=$(sample "${SLURM_ARRAY_TASK_ID:-1}")
T=${SLURM_CPUS_PER_TASK:-4}
SNPS=${SNPS:-$CORE/geno-calls-run1}      # run 1 SNP tables, <chr>.<strand>.tsv.gz
GENO_CHRS=${GENO_CHRS:-NC_059442.1 NC_059443.1 NC_059444.1 NC_059445.1 NC_059446.1}
RUN1_ID=${RUN1_ID:-LH00688}               # instrument of HN00292532
RUN2_ID=${RUN2_ID:-LH01236}               # instrument of HN00295877
A=$WORK/agree; D=$A/$s; mkdir -p "$D" logs
[ -f "$D/done" ] && { echo "$s already done"; exec bash code/18-run-agreement-summary.sh; }

# 1. the combined deduplicated BAM from gannet
bam=$D/$s.deduplicated.bam
if [ ! -f "$D/split.done" ] && [ ! -f "$bam.ok" ]; then
  wget -q -c -O "$bam" "$OUTWEB/dedup/$s.deduplicated.bam" && run samtools quickcheck "$bam" && touch "$bam.ok" \
    || { echo "$s: could not fetch the BAM from gannet"; exit 1; }
fi

# 2. one BAM per run on the five chromosomes. The deduplicated BAM keeps
# mates next to each other and Bismark places both mates on one sequence, so
# a read-level filter keeps whole pairs, as the extractor needs.
re="^($(echo $GENO_CHRS | sed 's/ /|/g'))\$"
if [ ! -f "$D/split.done" ]; then
  for r in 1 2; do
    id=RUN${r}_ID
    run samtools view -@ "$T" -b -o "$D/run$r.bam.part" \
      -e "rname=~\"$re\" && qname=~\"^${!id}:\"" "$bam" && mv "$D/run$r.bam.part" "$D/run$r.bam" \
      || { echo "$s: split for run $r failed"; exit 1; }
  done
  other=$(run samtools view -@ "$T" -c -e "rname=~\"$re\" && !(qname=~\"^$RUN1_ID:\") && !(qname=~\"^$RUN2_ID:\")" "$bam")
  { printf "sample\trun\talignments\n"
    for r in 1 2; do printf "%s\trun%s\t%s\n" "$s" "$r" "$(run samtools view -@ "$T" -c "$D/run$r.bam")"; done
    printf "%s\tother\t%s\n" "$s" "$other"; } > "$D/counts.tsv"
  cat "$D/counts.tsv"
  awk -F'\t' 'NR>1 && $2!="other" && $3==0 {bad=1} END {exit bad}' "$D/counts.tsv" \
    || { echo "$s: a run has no reads; check the read names (RUN1_ID, RUN2_ID)"; exit 1; }
  touch "$D/split.done"; rm -f "$bam" "$bam.ok"
fi

# 3. methylation per run, the extractor settings of code/05-extract.sh
for r in 1 2; do
  [ -f "$D/run$r.meth.done" ] && continue
  rm -rf "$D/meth$r"; mkdir -p "$D/meth$r"
  run bismark_methylation_extractor --paired-end --no_overlap \
    --ignore "${IGNORE_R1:-3}" --ignore_r2 "${IGNORE_R2:-9}" \
    --ignore_3prime "${IGNORE_3P_R1:-0}" --ignore_3prime_r2 "${IGNORE_3P_R2:-0}" \
    --gzip --bedGraph --buffer_size 10G --parallel $((T / 3 > 0 ? T / 3 : 1)) \
    -o "$D/meth$r" "$D/run$r.bam" > "$D/meth$r.log" 2>&1 \
    && mv "$D/meth$r/run$r.bismark.cov.gz" "$D/run$r.cov.gz" \
    && mv "$D/meth$r/run${r}_splitting_report.txt" "$D/run${r}_splitting_report.txt" \
    && mv "$D/meth$r/run$r.M-bias.txt" "$D/run$r.M-bias.txt" \
    || { echo "$s: extraction for run $r failed, see $D/meth$r.log"; exit 1; }
  rm -rf "${D:?}/meth$r"; touch "$D/run$r.meth.done"
done

# 4. allele counts per run at the run 1 SNPs, each bisulfite strand separately
# (CT-strand reads read A/G sites, GA-strand reads C/T sites; see
# code/12-genotypes.sh). Columns: chr pos ref alt, then ref,alt reads in run 1
# and run 2 for the alternate allele of the run 1 call.
ref=${WORK%/v2}/geno/ref/Ssal_v3.1.fa
if [ ! -s "$ref.fai" ] || [ ! -s "$ref" ]; then          # purged: build a copy for this check
  ref=$A/ref/Ssal_v3.1.fa
  if [ ! -s "$ref.fai" ]; then
    tmp=$A/ref/.build.$(hostname).$$; mkdir -p "$tmp"
    zcat "$GENOME_DIR"/*.fa.gz > "$tmp/Ssal_v3.1.fa" && run samtools faidx "$tmp/Ssal_v3.1.fa" \
      && { [ -s "$ref.fai" ] || { mv "$tmp/Ssal_v3.1.fa" "$ref" && mv "$tmp/Ssal_v3.1.fa.fai" "$ref.fai"; }; }
    rm -rf "${tmp:?}"
  fi
fi
[ -s "$ref.fai" ] || { echo "no indexed reference"; exit 1; }
for st in CT GA; do
  [ -f "$D/geno.$st.done" ] && continue
  sites=$D/sites.$st.tsv
  for c in $GENO_CHRS; do
    f=$SNPS/$c.$st.tsv.gz; [ -s "$f" ] || { echo "missing run 1 SNP table $f" >&2; exit 1; }
  done
  for c in $GENO_CHRS; do zcat "$SNPS/$c.$st.tsv.gz" | cut -f1-4; done > "$sites" \
    || { echo "$s: could not read the run 1 SNP tables"; exit 1; }
  for r in 1 2; do
    run samtools view -@ "$T" -u -q 20 -e "[XG]==\"$st\"" "$D/run$r.bam" \
      | run samtools sort -@ "$T" -m 2G -T "$D/tmp.$st.$r" -o "$D/run$r.$st.bam" - \
      && run samtools index "$D/run$r.$st.bam" || { echo "$s: $st BAM for run $r failed"; exit 1; }
  done
  run bcftools mpileup -f "$ref" -T "$sites" -a AD -q 20 -Q 20 -d 500 --skip-indels \
      "$D/run1.$st.bam" "$D/run2.$st.bam" -Ou 2> "$D/mpileup.$st.log" \
    | run bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' \
    | awk -F'\t' -v OFS='\t' '
        NR == FNR { alt[$1 ":" $2] = $4; ref[$1 ":" $2] = $3; next }
        { k = $1 ":" $2; if (!(k in alt) || $3 != ref[k]) next
          n = split($4, al, ","); j = 0; for (i = 1; i <= n; i++) if (al[i] == alt[k]) j = i
          out = $1 OFS $2 OFS ref[k] OFS alt[k]
          for (s = 5; s <= 6; s++) { split($s, ad, ","); a = (j ? ad[j + 1] : 0); out = out OFS ad[1] "," a }
          print out }' "$sites" - | gzip > "$D/geno.$st.tsv.gz.part" \
    && mv "$D/geno.$st.tsv.gz.part" "$D/geno.$st.tsv.gz" || { echo "$s: $st allele counts failed"; exit 1; }
  rm -f "$D"/run?.$st.bam "$D"/run?.$st.bam.bai "$sites"
  echo "$s $st: $(zcat "$D/geno.$st.tsv.gz" | awk -F'\t' '{split($5,a,",");split($6,b,","); if(a[1]+a[2]>0 && b[1]+b[2]>0) n++} END{print n+0}') SNPs with reads in both runs"
  touch "$D/geno.$st.done"
done

rm -f "$D"/run?.bam
touch "$D/done"
to_gannet "agree/$s/*.tsv" "agree/$s/*.txt" || echo "push to gannet failed"
exec bash code/18-run-agreement-summary.sh
