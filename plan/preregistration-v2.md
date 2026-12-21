# Pre-registration: re-analysis with both sequencing runs (v2)

**Status: Frozen, 2026-12-20**, before any locus-level test on the combined
data. Any change from here goes under *Deviations* at the end, with the date
and the reason, and results are reported against this version.

This fixes, before any combined test is run, what the re-analysis of the
18 head kidney libraries will test, how, and what each result would mean. The
v2 data add a second Macrogen run of the same libraries (HN00295877) to the
first (HN00292532): mean CpG depth 5.3–6.6× per library, against 1.7–2.4×
for run 1 alone. Background: [the results summary for run 1](../reports/results-summary.md),
[the integration plan](integrate-HN00295877.md) (this replaces its section 6),
[the run 1 analysis record](additional-analyses.md).

## 1. What has already been seen

A pre-registration is only as good as its account of what the analyst knew
when it was written. As of this draft:

- **Run 1 results, all of them.** The hypotheses below are built on them.
  Run 1 reads are about a third of every v2 library (26–37% of
  alignments), so **v2 tests are not independent of run 1**. All tests use
  the combined data only (decided 2026-12-20); results are reported as
  "with the added depth", not as an independent replication.
- **Per-library QC on v2** (`docs/metrics-v2.js`): mapping, duplication,
  conversion, depth and each library's overall CpG methylation, genome-wide.
  Group means of that last value (without `G1_HK5`) are visible from it:
  G1 84.20%, G2 84.85%, G6 84.77%. **So the global shift on v2 has, in
  effect, been seen** and H1 below is not a blind test; it is recorded so
  that its formal test is fixed in advance.
- **Run 1 vs run 2 agreement** (`code/18-run-agreement.sh`, `output/v2/qc/agreement/`):
  - each library is the same fish in both runs (no label swaps);
  - `G1_HK5` is the least methylated library in both runs (81.1% and 81.2%);
  - run 2 reads 0.12–0.27 points higher CpG methylation than run 1 in every
    library;
  - per-CpG correlation between runs is 0.71–0.76 at five or more reads in
    both.
  The per-library run 2 values on the five genotyping chromosomes are in
  that output too, so the global shift in run 2 alone has also been seen
  (five chromosomes only): without `G1_HK5`, G1 83.76%, G2 84.37%, G6
  84.34%, infected − control 0.60 points (run 1 on the same chromosomes:
  0.62). No test was run on these values.
- **Not seen:** any locus-level result (window, gene, promoter, CpG or
  region) on v2, any v2 genotype or relatedness result, any v2 variability
  result.

## 2. Data and samples

- **Libraries:** 18 (6 per group). `G1_HK5` is **excluded** from every
  primary analysis, as in run 1: it is 2.8–3.5 points less methylated on
  every chromosome, and the agreement check shows this is a property of the
  sample, not of a run. It is included in one sensitivity analysis.
- **Reads:** both runs combined, deduplicated jointly (the same molecules
  were sequenced twice: 1.74% of alignments in the pilot were duplicates
  across runs). Extraction settings as run 1 (R1 5′ 3 bases, R2 5′ 9 bases
  ignored, overlapping mates counted once).
- **Sequencing run is not a model term.** Every library holds both runs in
  similar proportions (run 2 is 63–74% of alignments), so the 0.17-point
  offset between runs moves libraries relative to each other by at most
  about 0.02 points. This is small against the effects in question.
- **Polymorphic CpGs:** masked, using the genome-wide run 1 SNP calls
  (2.71 million positions; `code/16-snp-mask.sh`). If v2 genotypes are
  called before the locus tests, the mask is the union of run 1 and v2
  calls.

## 3. Covariates

| Term | Source | Notes |
|---|---|---|
| `group` | design | G1 control, G2 seawater infection, G6 freshwater infection + seawater reinfection |
| `genetic_group` | run 1 relatedness (`data/samples.tsv`) | Two groups of nine. Equals `qc_cluster` once `G1_HK5` is out, so the run 1 model is unchanged. If v2 genotypes move a fish to the other group, both assignments are run and reported; the v2 one is primary. |
| `sex_sdY` | reads at *sdY* | As run 1. |
| `global_meth` | recomputed from v2 (`code/11-global-methylation.sh`, `RELEASE=v2`) | Each library's overall CpG methylation, centred. New column `global_meth_v2` in `data/samples.tsv`; the run 1 value is kept. |

## 4. Analysis units and filters

- **1 kb windows** (primary), as run 1: at least 10 reads and 3 covered CpGs
  in **every** included library. Same tiling as run 1, so windows can be
  matched.
- **Genes and promoters**, as run 1 (`code/10-features.sh`).
- **Single CpGs and regions (new):** CpGs with at least 5 reads in every
  included library. Exploratory (section 7).

## 5. Models and inference

- **Software:** DSS multi-factor beta-binomial (`DMLfit.multiFactor`,
  `DMLtest.multiFactor`) via `code/09-dss.R`, as run 1.
- **Model A (primary):** `group + genetic_group + sex_sdY + global_meth`,
  polymorphic CpGs masked, without `G1_HK5`. This is the run 1 final model.
  It asks for differences **beyond** the genome-wide shift.
- **Model B (secondary):** `group + genetic_group + sex_sdY`, same filters.
  Without `global_meth`, as in the run 1 depth check. It asks whether more
  windows differ at all, shift included.
- **Contrasts:** G2 vs G1, G6 vs G1, G6 vs G2.
- **Null distribution:** 100 label permutations (seeds 1–100), group labels
  shuffled within strata of the other factors in the model (genetic group ×
  sex), as `code/09b-dss-permute.sh` does. Run 1 used 20.
- **Test statistic for each contrast:** the number of loci at nominal FDR
  0.05. The nominal FDR is not calibrated here (run 1: about 250 windows
  per contrast with no effect at all), so a contrast counts as **having
  locus-level signal** only if its observed count exceeds the permutation
  distribution: empirical p = (1 + number of permutations with a count at
  least as high) / 101 < 0.05.
- **Reported for every contrast:** observed count, permutation median and
  95th percentile, empirical p, and the excess (observed − median).
  Individual loci are reported as candidates only for contrasts that pass.
- **No other multiple-testing claim** is made on window lists.

## 6. Hypotheses and predictions

### H1. Global shift (confirmatory, but not blind; see section 1)

Infected fish (G2 and G6) are more methylated overall than controls.

- **Test:** the run 1 test unchanged (`code/11-global-methylation.sh`,
  `RELEASE=v2`): infected − control difference in mean CpG methylation,
  without `G1_HK5`, two-sided permutation p from 20,000 label shuffles; and
  a linear model adjusted for conversion (non-CpG methylation), mean depth,
  sex and genetic group. Also by chromosome and by context (gene bodies,
  promoters, intermediate and high windows), as run 1.
- **Prediction:** a positive difference near 0.6 points, p < 0.05; uniform
  across chromosomes and contexts; G2 and G6 not different.
- **Run 2 alone:** the five-chromosome values already computed in the
  agreement check (section 1) are reported as they are, as a description,
  not as a test. No genome-wide run-2-only analysis is done.

### H2. Locus-level signal beyond the shift (confirmatory, the main test)

- **Test:** Model A, windows, the three contrasts, section 5 rule.
- **Run 1 result:** no contrast beyond chance (G6 vs G1 closest: 316 against
  a median of 250, 3 of 20 shuffles as high).
- **Prediction:** not made. Run 1 gives no basis for one: the depth check
  that suggests more signal at depth used Model B. This is the open
  question the deeper data are for. Either outcome is reported.

### H3. Signal grows with depth against control, not between infected groups (confirmatory)

- **Test:** Model B, windows with at least 20 reads in every library (the
  run 1 depth-check set, extended), the three contrasts.
- **Run 1 result (about 63 reads per window per library):** excess over
  the permutation median of 53 windows for G2 vs G1 and 100 for G6 vs G1
  (about 77 on average), and none for G6 vs G2.
- **Prediction:** an excess for **G2 vs G1 and G6 vs G1**, each above its
  run 1 excess and passing the section 5 rule; **no** excess for **G6 vs G2**
  (fails the rule).
- **Depth curve:** also thin v2 to the run 1 depth and to half of it
  (`DOWNSAMPLE`), one thinning each, 20 permutations each, and plot excess
  against depth with the run 1 points.

### H4. Antiviral gene set (confirmatory)

- **List:** `data/target-genes.tsv` as committed in `b7e5008` (2026-11-28,
  335 genes), unchanged (decided 2026-12-20). A list revised by the
  collaborators later is a deviation: run as an additional, exploratory
  analysis, never in place of this one.
- **Test:** genes and promoters, Model A and Model B, FDR within the list;
  set-level test against random gene sets matched in size, as
  `code/13-target-genes.sh`.
- **Prediction:** none for single genes. Run 1 hint to check: interferon
  gene bodies in G6 vs G2 with larger statistics than random sets
  (p = 0.01–0.02 in run 1). It counts as replicated only if p < 0.05 in the
  same direction in Model A.

### H5. Genetic group remains the largest structured source of variation (descriptive)

- Genetic group accounts for more windows than any treatment contrast
  (run 1: 3,351 against 245–316). Reported from Model A's covariate counts,
  with v2 relatedness if called.

## 7. Exploratory analyses (labelled as such wherever reported)

- **Single CpGs and DMRs:** Model A at CpGs (section 4), then DSS
  `callDMR` (p.threshold 1e-5, minlen 50 bp, minCG 3, dis.merge 100 bp).
  Count of DMRs per contrast against 20 permutations. Any DMR list is a
  candidate list.
- **Variability between fish** (`code/15-variability.sh`): infected against
  control and G6 against G2, 500 shuffles within genetic group, as run 1.
- **Sex-associated windows**, against sex shuffles within genetic group.
- **Reference methylome** (`code/14-pool-methylome.sh`,
  `code/17-low-meth-regions.sh`): descriptive, no test.

## 8. Sensitivity analyses

Each is reported next to the primary result, for H1–H4 where it applies:

1. With `G1_HK5` included.
2. Without the SNP mask.
3. Duplication rate as a covariate. G2 libraries have higher duplication
   (mean 21%, against about 17% in G1 and G6). This lowers depth but should
   not change methylation; the check is that results do not move.
4. Model A with the run 1 `global_meth` in place of the v2 value.

A result counts as robust if its pass/fail outcome under the section 5
rule is the same in sensitivity analyses 1–3.

## 9. What would change the reading

- **H1 holds, H2 fails:** the infection effect at this depth is a uniform
  shift (cell composition or handling), as in run 1.
- **H2 passes for a contrast against control:** there are loci that differ
  beyond the shift; candidate windows, genes and regions are reported, with
  the caveat that cell composition can also produce local differences.
- **H3 fails for the control contrasts:** the run 1 depth curve did not
  extrapolate; more sequencing is unlikely to help.
- **H3 shows an excess for G6 vs G2:** contrary to prediction; reported as
  such, and the earlier freshwater infection becomes testable.

## 10. Order of work

1. v2 genotypes and relatedness (if run), SNP mask update.
2. `global_meth_v2` (H1).
3. Model A and Model B windows with permutations (H2, H3); depth thinning.
4. Genes, promoters, target set (H4).
5. Exploratory and sensitivity analyses.
6. Report: `reports/results-summary.md` for v2, with every primary result
   next to its run 1 value and this document's prediction.

## Decisions made before freezing

1. **Run 2 alone, genome-wide: decided 2026-12-20, not done.** Every test
   uses the combined data. A run-2-only extraction would have allowed H1
   and H2 on reads run 1 never saw; the cost is that no result here is an
   independent replication of run 1, and the report says so.
2. **Antiviral gene list: decided 2026-12-20.** The 335 genes as committed
   in `b7e5008`, without waiting for the collaborators' review.
3. **Collaborator questions** that bear on H1 (sampling and extraction
   batches by group, tank per group) are still open. They do not change
   the tests, but they change the reading of H1.

## Deviations

1. **2026-12-20 — Model A collinearity diagnosis and fixed-offset option (post-hoc).**
   The frozen Model A (`group + genetic_group + sex_sdY + global_meth_v2`) was
   run and reported as pre-registered. Post-hoc design-matrix diagnostics
   (`code/20-posthoc-diagnostics.R`, n = 17 without `G1_HK5`) showed that
   `group + genetic_group + sex_sdY` explains R² = 0.482 of `global_meth_v2`
   (R² = 0.451 from `group` alone), inflating estimator variance (SE²)
   relative to Model B by **1.75× for G2 vs G1** and **1.68× for G6 vs G1**
   (VIFs 2.89 and 2.64 vs 1.65 and 1.57; **1.00×** for G6 vs G2). Because
   `group` is shuffled while `global_meth_v2` is held fixed in permutations,
   the observed data carry collinearity that null permutations lack, and a
   free per-locus slope can absorb real infected-vs-control differences.
   `code/09-dss.R` (plus `09-dss.sh` and `09b-dss-permute.sh`) was extended
   with design-matrix VIF/SE diagnostics and an optional collinearity-free
   fixed-offset mode (`GLOBAL_OFFSET=global_meth_v2`), which binomially thins
   methylated counts by `min(col) / col[i]` with `N` unchanged and without
   putting `global_meth_v2` into `FORMULA`. The pre-registered Model A verdict
   is unchanged; `GLOBAL_OFFSET` is recorded as a post-hoc follow-up option
   to run on Hyak.
2. **2026-12-20 — H1 post-hoc checks (post-extraction non-CpG, `genetic_group`,
   stratified permutations, and mapping/duplication sensitivity).**
   The frozen H1 test was run and reported as pre-registered (which used
   rounded pre-extraction `chh` from `docs/metrics-v2.js`, `qc_cluster`, and
   unstratified permutations). Post-hoc checks in `code/11-global-methylation.R`
   (updated for future runs) and `code/20-posthoc-diagnostics.R` (run locally
   using exact post-extraction `CHG+CHH` values saved as `noncpg_v2` in
   `data/samples.tsv`) additionally check: (a) stratified permutations within
   `genetic_group × sex_sdY`, (b) `genetic_group` in place of `qc_cluster` for
   the n = 18 model, (c) post-extraction `noncpg_v2` in place of rounded
   pre-extraction `chh`, and (d) correlations and OLS sensitivity models with
   unique mapping rate and duplication rate (`dup_v2`). These checks are
   labelled post-hoc alongside the pre-registered H1 numbers in
   `reports/results-summary.md`.
3. **2026-12-21 — Fixed-offset window test and fragment-length check (post-hoc).**
   Both follow-ups named in deviations 1 and 2 were run on Hyak; neither
   changes a pre-registered verdict.
   (a) Fixed offset: Model B's formula (`group + genetic_group + sex_sdY`,
   without `G1_HK5`, SNP-masked, 20+ reads, 1.88 M windows) with
   `GLOBAL_OFFSET=global_meth_v2` (thinning seed 1; scale factors 0.981–1),
   100 label permutations stratified as for Model B (`B-offset-min20`). Large
   windows (`|diff| ≥ 10`) against the permutation median: G2 vs G1 81 vs 51
   (p = 0.099), G6 vs G1 89 vs 46.5 (p = 0.030), G6 vs G2 48 vs 50 (p = 0.55),
   against 177, 160 and 50 in Model B; FDR-0.05 windows 159, 157 and 72
   (p = 0.12, 0.040, 0.75). The positive skew of Model B (477/79 and 301/75
   higher/lower) is gone (80/79 and 65/92). The Model B excess is read as the
   global shift amplified at noisy windows; the G6 vs G1 remainder is an
   exploratory hint, not a finding.
   (b) Fragment length (`code/21-insert-size.sh`, `code/21-insert-size.R`):
   |TLEN| of read 1 in every proper primary pair of each deduplicated BAM.
   Median fragment length does not differ by group (G1 293, G2 283, G6
   281 bp; ANOVA p = 0.19) and does not correlate with `global_meth_v2`,
   mapping rate or `dup_v2`; G6 has slightly more fragments < 150 bp
   (p = 0.03). Fragmentation is not the technical explanation for H1.
