# Additional analyses from the current data

Written 2026-11-28. Status of every item: **planned, not started**, unless noted. Items A, B, C, E and F are done, D has a first pass, and G waits on data.

## Why this plan exists

The 18 head kidney WGBS libraries have about 2× per CpG each (1.7–2.4×). With
that depth the treatment comparison gave:

- a modest excess of 1 kb windows against control (343 and 320 at FDR 0.05,
  about 210 expected by chance from label permutations);
- nothing between the two infected groups (197 against about 210);
- nothing beyond chance at gene or promoter level;
- two sources of variation larger than treatment: the outlier `G1_HK5`
  (about 3 points less methylated genome-wide) and an unexplained split of the
  libraries into two clusters (3,000–4,350 windows differ).

The libraries themselves are sound (low duplication, about 99% conversion, one
flowcell and lane). This plan lists what else the existing data can support,
without new sequencing. Results and limits so far are on the
[dashboard](https://sr320.github.io/project-ssal-ipn/).

## What is already on hand

| Item | Where |
|---|---|
| Strand-merged CpG coverage per library | Hyak `methylation/*.merged_CpG_evidence.cov.gz`; gannet `output/methylation/` |
| Deduplicated BAMs | gannet `output/dedup/*.deduplicated.bam` (moved off Hyak) |
| Read counts per 1 kb window, gene and promoter | Hyak `qc/sample-qc/tiles-1000/`, `features/gene/`, `features/promoter/` |
| Annotation (NCBI GTF, 65,350 genes) | Hyak `/gscratch/srlab/sr320/project-ssal-ipn/genome/` |
| Sample sheet with group, sex (`sex_sdY`) and QC cluster (`qc_cluster`) | `data/samples.tsv` |
| DSS model, permutation and downsampling machinery | `code/09-dss.R`, `code/09-dss.sh`, `code/09b-dss-permute.sh` |

All heavy steps run on Hyak (ckpt first), read from gannet when files are no
longer on scrubbed, and push results to gannet under `output/`, as in the
main workflow.

## Order of work

| Order | Analysis | Why this position | Compute |
|---|---|---|---|
| 1 | A. Global methylation shift (**done**) | Cheap, bears directly on treatment | minutes |
| 2 | B. Relatedness from genotypes and SNP mask (**done**) | Resolves the largest unknown (the two clusters) | hours, needs BAMs |
| 3 | C. Targeted gene sets (**done**) | High power per test, cheap once the list exists | minutes |
| 4 | D. Reference methylome (**first pass done**) | Certain output, independent of treatment | about an hour |
| 5 | E. Variability between fish (**done**) | Cheap, exploratory | minutes |
| 6 | F. Sex-associated methylation (**done**) | Mostly done, needs write-up | minutes |
| 7 | G. Pairing with expression | Depends on data we may not have | unknown |

---

## A. Global methylation shift after infection

**Status: done 2026-11-28** (`code/11-global-methylation.sh`, results on gannet
under `output/global/`). Infected minus control is 0.61 points without
`G1_HK5` (permutation p = 0.004; adjusted for conversion, depth, sex and QC
cluster p = 0.02). It is unrelated to conversion, absent in unmethylated
windows, and uniform: all 29 chromosomes (0.55 to 0.68), gene bodies, and
intermediate and highly methylated windows alike. G2 and G6 do not differ.
A uniform shift points to cell composition or a handling difference between
control and infected groups, not to regulation of particular loci.

The window test was rerun with overall methylation per library as a covariate
(`global_meth` in `data/samples.tsv`; `output/dss/perm-global-adj/`), with 20
label permutations: G2 vs G1 274 windows against a chance median of 269,
G6 vs G2 244 against 246, G6 vs G1 339 against 242 (matched by 1 of 20
shuffles). The skew towards higher methylation in infected fish disappeared.
The earlier excess for G2 against control was therefore the global shift; a
small excess remains for G6 against control. Open: whether control and
infected fish were sampled or extracted separately.

**Question.** Is overall CpG methylation higher in infected fish than in controls?

**What we have.** A first look, not yet checked: mean methylation is 84.18% in
G1 (without `G1_HK5`), 84.83% in G2 and 84.74% in G6. Infected against control:
p = 0.02 (t-test) and 0.01 (rank test) without `G1_HK5`; p = 0.07 (t-test)
with it. G2 against G6: p = 0.65. In the window test, significant windows were
mostly higher in infected fish (266 against 77 for G2 vs G1), which a small
global shift would produce.

**Method.**
1. Per library, methylation over all CpGs and separately by context: promoters,
   gene bodies, intergenic, repeats if a repeat annotation is available, and by
   window methylation class (low, intermediate, high).
2. Model methylation by group with conversion rate (non-CpG methylation),
   mean depth, sex and QC cluster as covariates; repeat without `G1_HK5`.
3. Check whether the shift is uniform across chromosomes and contexts. A
   uniform shift points to conversion or cell composition; a shift confined to
   some contexts points to biology.
4. Permute group labels for an empirical p-value.

**Output.** One table and one figure per context; a finding on the dashboard.

**Caveats.** Seventeen or eighteen values; a 0.6 point difference is the same
size as library-to-library variation in conversion. Head kidney is a mixed
tissue, so a shift may be a change in cell composition and not in methylation
within cells. This cannot be separated with these data alone.

**Script to write.** `code/11-global-methylation.R` (reads the window and
feature counts; no job needed, or one short ckpt job).

---

## B. Relatedness from genotypes: are the two clusters family?

**Status: done 2026-11-28** (`code/12-genotypes.sh`, `code/12b-call-variants.sh`,
`code/12-relatedness.R`; results on gannet under `output/geno/relatedness/`).
Yes: the fish form two genetic groups of nine. From 263,263 SNPs on five
chromosomes, pairs within a group differ at 31-45% of sites (one read drawn
per fish) and pairs between groups at 46-52%, with no overlap; the genetic
axis correlates with methylation PC2 at r = -0.78. The groups match the QC
clusters for 17 of 18 fish; `G1_HK5` is genetically in group B. Recorded as
`genetic_group` in `data/samples.tsv`. Not done: whether the groups are
families or strains (question for the collaborator).

**Step 4: done 2026-12-01** (`code/12-genotypes.sh` and
`code/12b-call-variants.sh` with `GENO_CHRS=all`, `code/16-snp-mask.sh`;
results on gannet under `output/geno/snp-mask/` and
`output/dss/snpmask-global-adj/`, `output/dss/perm-snpmask-global-adj/`).
Genotypes were called genome-wide: 2.71 million SNP positions, and 335,240
CpGs with reads are polymorphic, in 292,450 windows. In each library 0.82-0.84%
of CpGs and about 0.9% of reads sit on a SNP. Those CpGs read 49-52% methylated
against 82-85% overall, as C>T alleles should. Windows significant in the
earlier runs hold them no more often than tested windows (odds ratio
0.84-1.18, every p >= 0.16).

Then the window test was rerun with those CpGs removed, using the same
model as `perm-global-adj` (group + QC cluster + sex + global methylation,
without `G1_HK5`) and 20 label shuffles:

| Contrast | Unmasked (median of shuffles) | Masked (median) | Shuffles as high, masked |
|---|---|---|---|
| G2 vs G1 | 274 (269) | 271 (278) | 12 of 20 |
| G6 vs G1 | 339 (242) | 316 (250) | 3 of 20 |
| G6 vs G2 | 244 (246) | 245 (256) | 12 of 20 |

The G6 vs G1 excess, already weak, is now within chance. Masking removed
few of its windows, so SNPs were not driving it. At this depth, no
contrast has locus-specific windows beyond chance once the global shift is
in the model.

**Question.** Do the two QC clusters correspond to genetic groups (families or
crosses)?

**Method.**
1. Call variants from the deduplicated BAMs with a bisulfite-aware caller
   (candidates: BISCUIT `pileup`, Bis-SNP, or `bcftools` restricted to
   positions and strands not affected by conversion). Check what the lab
   container has before choosing.
2. At 2× per fish, individual genotypes are unreliable. Use genotype
   likelihoods for pairwise relatedness (for example ANGSD with NGSrelate, or
   a simple identity-by-state on sites covered in both fish), not hard calls.
3. Cluster fish on relatedness and compare with `qc_cluster`, treatment group
   and sex.
4. If clusters match genetic groups: mask or model C/T and G/A variant CpGs,
   which read as methylation differences, and rerun the window test.

**Input.** BAMs are on gannet only; fetch one at a time to scrubbed, as the
main pipeline does, and delete after use.

**Output.** Relatedness matrix, a figure against the QC clusters, and a list
of CpGs that are polymorphic in this population.

**Caveats.** Low depth limits resolution to close relatives (full or half
sibs), which is what family structure in a hatchery cohort would be. The
collaborator's pedigree or cross records would answer this faster; ask first.

**Scripts to write.** `code/12-genotypes.sh` (ckpt array, 18), `code/12-relatedness.R`.

---

## C. Targeted tests on pre-specified genes

**Status: done 2026-11-28** (`data/target-genes.tsv` and its rules, committed
before testing; `code/13-target-genes.sh`; results on gannet under
`output/targets/`). 335 genes on the list, 272 gene bodies and 222 promoters
tested. No gene passes within-list FDR 0.05 in both models, and the number of
list genes with p < 0.01 matches random gene sets in every contrast. One hint:
in gene bodies for G6 vs G2, list genes have slightly larger test statistics
than random sets (p = 0.02 and 0.01), carried by interferon genes; 6 of 84
set-level tests are below 0.05 where about 4 are expected. The list was built
from annotation descriptions and has not been reviewed by the collaborators.
The IPNV locus is defined as the genes within 200 kb of `ula1` and the two
B-cadherin genes on NC_059467.1, not as in step 1 below.

**Question.** Do genes with a prior reason to respond to IPNV differ between
groups, when only those genes are tested?

**Method.**
1. Fix the list before looking at results: interferon pathway and
   interferon-stimulated genes (for example `mx`, `irf` family, `stat1`,
   `isg15`, `rsad2`/viperin, `ifit`), antigen presentation, and the IPNV
   resistance locus (`cdh1` region on ssa26) with its neighbours. Record the
   list and its source in `data/target-genes.tsv`.
2. Reuse the gene and promoter counts and the DSS model (group + QC cluster +
   sex, without `G1_HK5`), restricted to the list; FDR within the list.
3. Permute labels as in `09b-dss-permute.sh` for the chance rate.
4. Also test the list as a set: is the distribution of test statistics for the
   list shifted against all genes?

**Output.** A table per contrast for the list; one set-level test per contrast.

**Caveats.** The choice of list is the analysis; it must be fixed first and
kept in the repo. Many salmon immune genes are duplicated, and unique mapping
is lower in duplicated regions.

**Script to write.** Small addition to `code/09-dss.R` (an optional list of
feature IDs to keep) or a filter step before it.

---

## D. Reference head kidney methylome

**Status: first pass done 2026-11-28** (`code/14-pool-methylome.sh`,
`code/14-methylome-summary.R`; results on gannet under `output/methylome/`).
Pooled over the 17 libraries other than `G1_HK5`: 45.3 of 49.0 million CpGs
have reads, 39.0 million have ten or more (80%), mean depth 36.7x over covered
CpGs; overall methylation 84.6%; 81.3% of CpGs highly methylated, 13.4%
intermediate, 5.4% unmethylated. Methylation falls to 16% just downstream of
the start of protein-coding genes. Delivered: per-CpG table for five pools,
bedGraph tracks, gene-start and gene-body profiles, promoter and gene body
methylation per gene. Unmethylated and low-methylated regions called
2026-12-01 (`code/17-low-meth-regions.sh`; `output/methylome/regions/`):
28,660 UMRs, mostly at gene starts, and 48,161 LMRs, mostly in gene bodies
and between genes, at FDR 2.3%; 54% of protein-coding promoters overlap a
UMR. Not done: step 3 (duplicated gene pairs; needs a list of ohnolog
pairs), repeats (needs a repeat annotation), bigWig tracks.

**Question.** What does the methylation landscape of Atlantic salmon head
kidney look like on Ssal_v3.1?

**Method.**
1. Sum counts over the six libraries of each group (about 12× per CpG) and
   over all 18 (about 36×); leave out `G1_HK5` in a second version.
2. Describe: distribution of CpG methylation; methylation by feature
   (promoter, first exon, gene body, intergenic, CpG islands, repeats);
   profile across gene bodies and around the gene start; unmethylated and
   low-methylated regions as candidate regulatory elements.
3. Duplicated gene pairs from the salmonid whole-genome duplication: compare
   promoter and gene body methylation within pairs.
4. Publish pooled bedGraph or bigWig tracks on gannet for genome browsers.

**Output.** Tracks, summary tables and figures; a candidate data note.

**Caveats.** Pooled data average over fish, sexes and treatments. About 30% of
CpGs have no reads in a single library; the pooled fraction needs measuring.

**Scripts to write.** `code/13-pool-coverage.sh` (ckpt job),
`code/13-methylome-summary.R`.

---

## E. Variability between fish

**Status: done 2026-11-28** (`code/15-variability.sh`; results on gannet under
`output/variability/`). No difference between treatment groups: between-fish
spread beyond read sampling is about 4.0 points in G1 and 3.95 in G2 and G6
(infected against control p = 0.46, G6 against G2 p = 0.98, 500 label
shuffles within genetic group). The absolute value is overstated by uneven
CpG coverage within windows; only the group comparison is meaningful.

**Question.** Does infection change how variable methylation is between fish,
even where means do not differ?

**Method.**
1. Per window (10 or more reads in every library), estimate between-fish
   dispersion within each group from the beta-binomial fit, which separates
   biological spread from read sampling.
2. Compare dispersion between groups (infected against control), with
   permutations for the chance rate.
3. Report the most variable windows across all fish as candidate
   genetically or developmentally variable regions.

**Caveats.** At 2× per CpG, dispersion estimates are noisy and tied to depth;
compare groups only on windows with similar depth. Variable windows will
include polymorphic CpGs (see B).

**Script to write.** `code/14-variability.R`.

---

## F. Sex-associated methylation

**Update 2026-11-28: done.** Shuffling sex within genetic group (20 runs) gives
151 to 366 windows at FDR 0.05, median 224; the observed 129 is below every
shuffled run, so there is no sex signal beyond chance at window level. The
windows are scattered and none is near *sdY* (windows there are excluded
because females have no reads). Table: `output/dss/perm-sex/permutations.tsv`;
the windows themselves: `output/dss/ref/covariate_sex_sdYM.sig.tsv`.

**Status.** Partly done. Sex is called for every fish from reads at *sdY*
(6 males, 12 females; `data/samples.tsv`). The DSS runs already test sex as a
covariate: 129–213 windows at FDR 0.05, against a chance rate that has been
measured for group but not yet for sex.

**Remaining.**
1. Permute sex labels for the chance rate.
2. Describe the windows: location, the *sdY* region on NC_059444.1, known sex
   chromosome regions.
3. Note the imbalance: 3 males in G1, 1 in G2, 2 in G6.

**Script to write.** A permutation mode for a covariate in `code/09-dss.R`.

---

## G. Pairing methylation with expression

**Question.** Does promoter or gene body methylation track expression across
fish?

**Depends on.** RNA-seq (or qPCR) from the same fish and tissue. Not known to
exist; ask the collaborator.

**Method, if data exist.** Per gene, correlate promoter methylation with
expression across fish, with treatment group, sex and QC cluster as
covariates; then test whether genes differentially expressed after infection
show methylation differences, as a targeted set (see C).

---

## Questions for the collaborator

These unblock several items above.

1. Family or cross of each fish (B, and the two-cluster finding).
2. Extraction and library preparation batches (the two-cluster finding).
3. Anything different about the fish or sample behind `G1_HK5`.
4. Whether RNA-seq or other data exist for the same fish (G).
5. Whether the libraries can be sequenced deeper, and at what cost. The
   downsampling check of Nov 28 found that the excess of windows against
   control grows with depth (about 3, 17 and 77 windows at a quarter, a half
   and full depth), while G6 vs G2 shows no excess at any depth.

## Not possible with these data

- Detecting the virus: IPNV is an RNA virus and these are DNA libraries.
- Single-CpG calls per fish: 9–17% of CpGs have five or more reads per library.
- Separating cell-composition change from methylation change within cells:
  that needs cell-type reference methylomes or sorted cells.
