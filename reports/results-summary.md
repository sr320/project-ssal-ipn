# Head kidney methylation after IPNV infection: results summary (v2, both runs)

Atlantic salmon, whole-genome bisulfite sequencing, 18 fish, both sequencing
runs combined. Status as of 2026-12-21. Details, figures and every table: the
[dashboard](https://sr320.github.io/project-ssal-ipn/).

Every confirmatory result below was fixed in advance in
[plan/preregistration-v2.md](../plan/preregistration-v2.md), frozen 2026-12-20
before any locus-level test on the combined data, and is reported here next to
its run 1 value and the prediction the pre-registration made. The run 1
analysis is archived in
[results-summary-run1.md](results-summary-run1.md).

**One caveat applies to everything here.** Run 1 reads are 26–37% of every v2
library, so no result below is an independent replication of run 1. These are
the run 1 questions asked again with about three times the depth.

## In brief

1. **The global shift held.** Infected fish are 0.60 points more methylated
   than controls (run 1: 0.61), uniform across all 29 chromosomes and across
   contexts. This was the prediction, and it is the most robust result in the
   data set. It still fits a change in the cell make-up of head kidney or a
   difference in handling between groups, and these data cannot separate the
   two.
2. **With three times the depth there is still no locus-level treatment
   effect** once each library's overall methylation is in the model. No
   contrast beats its permutation distribution. The pre-registration made no
   prediction here; this was the open question the deeper data were for, and
   the answer is negative. A post-hoc check that removes the shift as a fixed
   offset (avoiding Model A's loss of power) agrees: the large-effect windows
   Model B finds in excess shrink to near chance and lose their skew toward
   higher methylation in infected fish.
3. **Without the shift in the model, both infected groups differ from control
   far beyond chance, and G6 vs G2 does not** — exactly as predicted, and with
   each excess well above its run 1 value. Read with the first two findings,
   this is the uniform shift seen window by window, not a set of specific loci.
   DNA fragment length does not explain the shift (post-hoc, below).
4. **Genetic background is still the largest structured source of variation**,
   by a wider margin than in run 1: 9,390 windows against 174–268 for any
   treatment contrast.
5. **The antiviral gene set failed.** The run 1 interferon hint did not
   replicate, and set-level tests are at the chance rate.

The pooled data also give a reference head kidney methylome at about three
times the run 1 pooled depth. It remains the most solid product of this data
set.

## Design and data

| Group | Treatment | Fish |
|---|---|---|
| G1 | uninfected control | 6 |
| G2 | first IPNV infection in seawater (54 dpi) | 6 |
| G6 | infection in fresh water (day 1), reinfection in seawater (54 dpi) | 6 |

All fish moved to seawater at 40 dpi. Head kidney was sampled 14 days after
the seawater challenge. The three contrasts are G2 vs G1 (a primary infection
in seawater), G6 vs G1 (reinfection after an earlier freshwater infection) and
G6 vs G2 (the effect of the earlier freshwater infection).

### What the second run added

The same 18 libraries were sequenced again (Macrogen HN00295877, report
2026-12-15) on one flowcell and lane, giving about three times the reads of
run 1. The two runs were deduplicated jointly, since 1.74% of alignments in
the pilot were duplicates across runs, and extraction settings are unchanged.

| | Run 1 | Both runs |
|---|---|---|
| Mean CpG depth per library | 1.7–2.4× | 5.3–6.6× |
| CpGs with 5+ reads in a library | 9–17% | 44–54% |
| CpGs with 10+ reads in a library | — | 18–25% |
| 1 kb windows with 10+ reads in every library | 1.34 M | 2.05 M |
| 1 kb windows with 20+ reads in every library | 0.77 M | 1.88 M |

Mapping is 70.5–73.9% and conversion about 99% (non-CpG methylation 1.1% or
less), with no difference between groups.

**The runs agree.** Each library is the same fish in both runs (allele
mismatch 0.22–0.24 within a library against 0.28–0.36 for the closest other
fish, from about 394,000 SNPs), and per-CpG correlation between runs is
0.71–0.76 at five or more reads in both, about what read sampling alone
allows. Run 2 reads 0.12–0.27 points higher than run 1 in every library; run 2
is 63–74% of each library, so this moves libraries relative to each other by at
most about 0.02 points and sequencing run is not a model term.

**`G1_HK5` is still the outlier.** It is 81.67% methylated against 83.87–85.47%
in the other 17 libraries, and it is the least methylated library in run 1
alone and in run 2 alone, so this is a property of the sample rather than of a
run. Its depth, mapping and conversion are ordinary. It is left out of every
primary analysis, as in run 1, and included in one sensitivity analysis.

**Duplication differs by group.** G2 libraries duplicate at 16.3–24.4% (mean
21.1%) against 17.1% in G1 (without `G1_HK5`) and 16.7% in G6. Higher
duplication lowers unique depth and, in WGBS, can accompany lower DNA input or
greater fragmentation, where preferential loss of unmethylated fragments can
slightly raise apparent CpG methylation. Here `dup_v2` correlates weakly with
`global_meth_v2` (r = +0.31, p = 0.22), and unique mapping efficiency correlates
negatively (r = −0.52, p = 0.032). Duplication is one of the pre-registered
sensitivity checks, and both mapping and duplication are checked post-hoc
under H1 and *Sensitivity analyses* below.

## H1: the global shift held

Mean CpG methylation, without `G1_HK5`:

| Group | v2 | Run 1 |
|---|---|---|
| G1 (control) | 84.31% | 84.18% |
| G2 | 84.94% | 84.83% |
| G6 | 84.89% | 84.74% |

- **Size and significance:** infected minus control is **0.60 points**
  (permutation p = 0.003; adjusted for conversion, depth, sex and genetic
  group, p = 0.03). Run 1: 0.61 points, p = 0.004 and 0.02. G2 and G6 do not
  differ (p = 0.80).
- **Prediction:** a positive difference near 0.6 points, p < 0.05, uniform,
  with G2 and G6 alike. **Held on every part.**
- **Uniform:** higher in infected fish on all 29 chromosomes (0.55–0.65
  points), in gene bodies (0.59) and in intermediate and high windows (0.61
  and 0.60). Unmethylated windows do not shift at all (6.07% against 6.06%),
  which is where unconverted cytosines would show most. Promoters shift by
  about 1 point with more scatter (p = 0.10).
- **Not conversion:** non-CpG methylation is unrelated to the shift (slope
  −0.17, p = 0.90).
- **Not blind:** per-library methylation values were visible before the
  pre-registration was frozen, which the pre-registration records. The formal
  test was fixed in advance; the result was not a surprise.
- **Post-hoc H1 checks** (`code/20-posthoc-diagnostics.R`, exact
  post-extraction `CHG+CHH` `noncpg_v2` in `data/samples.tsv`, and
  `genetic_group` in place of `qc_cluster` for n = 18; recorded under
  *Deviations* in the pre-registration):
  - **Stratified permutations** (within `genetic_group × sex_sdY`, 20,000
    draws): without `G1_HK5`, **p = 0.0074** (unstratified p = 0.0026 in the
    same script; pre-registered run 0.003); all 18, **p = 0.0025**.
  - **Post-extraction non-CpG and `genetic_group`:** without `G1_HK5`, the
    primary OLS model gives **+0.557 points** (p = 0.046, df = 11), with
    non-CpG slope −0.569 (p = 0.72). All 18 gives **+1.280** (p = 0.0098,
    df = 12). Note that pre-registered `chh` was rounded to 0.1 points and
    pre-extraction, leaving little variance for regression; post-extraction
    `noncpg_v2` varies from 0.7600% to 1.0747% (group means without `G1_HK5`:
    G1 0.9028%, G2 0.8575%, G6 0.8186%; overall r = −0.41, p = 0.11, but
    r = +0.85 within G2). The lack of shift in unmethylated `<20%` windows
    (6.07% vs 6.06%) remains the stronger evidence against conversion failure.
  - **Mapping rate and duplication sensitivity (n = 17):** unique mapping
    efficiency correlates negatively with `global_meth_v2` overall
    (**r = −0.521**, p = 0.032) and **within every group** (G1 −0.250,
    G2 −0.724, G6 −0.606), with group means slightly lower in infected fish
    (G1 72.22%, G2 71.87%, G6 71.22%). Adding `mapping` to the full OLS model
    reduces the estimate to **+0.467** (p = 0.091, df = 10; mapping slope
    −0.134, p = 0.23), though a parsimonious `infected + mapping` model keeps
    **+0.502** (p = 0.0098, df = 14; mapping slope −0.143, p = 0.089). Adding
    `dup_v2` gives **+0.536** (p = 0.074, df = 10; duplication slope +0.011,
    p = 0.78). Adding both gives **+0.460** (p = 0.123, df = 9). With all 18
    libraries, `infected` stays significant in every sensitivity model
    (+1.004 to +1.283, p = 0.0098–0.033).
  - **Fragment length (insert size), post-hoc** (`code/21-insert-size.sh`,
    every read pair of each deduplicated BAM, 64–86 M fragments per
    library): median fragment length is 293, 283 and 281 bp in G1, G2 and G6
    (ANOVA p = 0.19; without `G1_HK5` p = 0.27) and is unrelated to overall
    methylation (Spearman ρ = −0.14, p = 0.58; without `G1_HK5` −0.02). G6
    carries slightly more short fragments (< 150 bp: 4.7%, 5.0% and 6.2%;
    ANOVA p = 0.03, Kruskal–Wallis p = 0.018), but G2 — where the shift is
    as large — matches G1, and infected vs control is not significant
    (p = 0.09). Fragment length is also unrelated to unique mapping rate
    (r = −0.05 for the median, −0.09 for the short fraction) and to
    duplication (r = −0.05 and −0.36, p ≥ 0.13), so it does not explain the
    mapping-rate correlation or G2's higher duplication. Adding it to a
    simple `infected` model leaves the shift unchanged (+0.60, p = 0.007 with
    the short fraction; +0.69, p = 0.002 with the median; n = 17, OLS).
    `G1_HK5` has ordinary fragment lengths (median 295 bp), so its low
    methylation is not a fragmentation artefact. Two libraries have longer
    fragments, one control and one infected (`G1_HK4` 321 bp, `G2_HK6`
    306 bp). [Per-library table](https://gannet.fish.washington.edu/v1_web/project-ssal-ipn/output/v2/insert-size/summary.tsv),
    [tests](https://gannet.fish.washington.edu/v1_web/project-ssal-ipn/output/v2/insert-size/tests.tsv),
    [figure](https://gannet.fish.washington.edu/v1_web/project-ssal-ipn/output/v2/insert-size/insert-size.png).

**Reading, unchanged from run 1 — with an added technical caveat.** A shift
this even fits a change in cell composition of head kidney after infection, a
difference in how control and infected fish were sampled or processed, or a
subtle library/DNA-quality gradient tracking mapping rate. Fragment length has
now been checked and is not that gradient. Separating the rest needs cell-type
reference methylomes, sorted cells, DNA-input and integrity records, or the
collaborators' records of sampling and extraction batches. This
is the single most valuable missing piece of information in the project.

## H2: no locus-level signal beyond the shift

Model A (group + genetic group + sex + overall methylation, without `G1_HK5`,
polymorphic CpGs masked), 2.05 M windows with 10+ reads in every library,
against 100 label permutations shuffled within genetic group and sex. A
contrast counts as having signal only if its count exceeds the permutation
distribution at empirical p < 0.05.

| Contrast | Observed | Permutation median | Shuffles as high | p |
|---|---|---|---|---|
| G2 vs G1 | 268 | 196 | 11 of 100 | 0.12 |
| G6 vs G1 | 200 | 178 | 38 of 100 | 0.39 |
| G6 vs G2 | 174 | 184.5 | 61 of 100 | 0.61 |

**No contrast passes.** Run 1, same model, also none (G6 vs G1 closest, 316
against a median of 250). The nominal FDR is not calibrated here — about 180
to 200 windows per contrast pass with no treatment effect at all — so these
window lists are chance-level and no candidate loci are reported from them.

The pre-registration deliberately made no prediction for H2: run 1 gave no
basis for one, because the depth check that suggested more signal at depth used
Model B. The answer is that three times the depth does not produce
locus-specific treatment signal once the genome-wide shift is accounted for in
Model A.

**Collinearity and power caveat (post-hoc, `code/20-posthoc-diagnostics.R`).**
Model A has the same collinearity structure flagged for duplication rate in
*Sensitivity analyses* below: across the 17 included fish,
`group + genetic_group + sex_sdY` explains **R² = 0.482** of `global_meth_v2`
(R² = 0.451 from `group` alone). Fitting `global_meth_v2` as an unconstrained
free slope inflates estimator variance (SE²) relative to Model B by **1.75× for
G2 vs G1** and **1.68× for G6 vs G1** (VIFs 2.89 and 2.64 vs 1.65 and 1.57),
effectively reducing sample size by ~40–43% on 11 residual df, while leaving
G6 vs G2 untouched (1.00×). In permutations, `group` is shuffled while
`global_meth_v2` stays fixed, so null permutations lack the collinearity present
in the observed data; and a free per-locus slope can absorb genuine
locus-specific infected-vs-control differences. Meanwhile, in Model B (no
`global_meth_v2`), large-effect windows (`|diff| ≥ 10` points) also exceed
chance — at 20+ reads, **177 vs median 63** (p = 0.020) for G2 vs G1 and
**160 vs 62** (p = 0.010) for G6 vs G1 (G6 vs G2: 50 vs 62, p = 0.752),
strongly skewed positive (159 pos / 39 neg and 134 pos / 52 neg at 10+ reads).
A uniform +0.60-point shift should not create many true 10-point shifts on its
own, though Model B can still amplify small positive differences at noisy
windows (where `meth_G1` medians are ~75–76% and lower-bound sampling variance
is largest).

**Fixed-offset check (post-hoc, run 2026-12-21).** To separate
tail-amplification from real locus-specific effects without Model A's loss of
power, the shift was removed as a fixed offset rather than a free slope:
each library's methylated reads were thinned by `min(col) / col[i]` of
`global_meth_v2` (scale factors 0.981–1, so at most 2% of methylated reads,
total reads unchanged; `GLOBAL_OFFSET=global_meth_v2`, one thinning seed),
then the Model B formula was fitted on the same 1.88 M windows with 20+ reads,
without `G1_HK5`, against 100 label permutations.

| Contrast | Windows at FDR 0.05: Model B → offset (perm. median, p) | `\|diff\| ≥ 10`: Model B → offset (perm. median, p) | Higher / lower in first group, Model B → offset |
|---|---|---|---|
| G2 vs G1 | 556 (151.5, 0.010) → **159** (104, 0.12) | 177 (63, 0.020) → **81** (51, 0.099) | 477 / 79 → 80 / 79 |
| G6 vs G1 | 376 (134, 0.010) → **157** (87, 0.040) | 160 (62, 0.010) → **89** (46.5, 0.030) | 301 / 75 → 65 / 92 |
| G6 vs G2 | 97 (141.5, 0.82) → **72** (96.5, 0.75) | 50 (62, 0.75) → **48** (50, 0.55) | 42 / 55 → 35 / 37 |

Removing the shift as an offset takes away most of Model B's excess and all of
its skew: what remains is balanced between higher and lower windows. For
G2 vs G1 nothing exceeds chance. **The Model B large-effect excess was mostly
the uniform shift amplified at noisy windows, not locus-specific biology,**
and H2's negative answer does not depend on Model A's power loss.
G6 vs G1 keeps a modest excess (89 large windows against a median of 46.5,
p = 0.03; 157 against 87 at FDR 0.05, p = 0.04), no longer skewed toward
higher methylation. It is one of two infected-vs-control contrasts (about
p = 0.06 after allowing for both), post-hoc, from a single thinning seed, and
100 permutations cannot resolve p below 0.01, so it is recorded as an
exploratory hint, and no candidate loci are reported from it.
[Summary](https://gannet.fish.washington.edu/v1_web/project-ssal-ipn/output/v2/dss/B-offset-min20/summary.tsv),
[permutations](https://gannet.fish.washington.edu/v1_web/project-ssal-ipn/output/v2/dss/perm-B-offset-min20/permutations.tsv).

## H3: more depth, more windows — but they are the shift

Model B (Model A without overall methylation), 1.88 M windows with 20+ reads
in every library, 100 permutations.

| Contrast | Observed | Median | p | Excess (v2) | Excess (run 1) |
|---|---|---|---|---|---|
| G2 vs G1 | 556 | 151.5 | 0.01 | 404 | 53 |
| G6 vs G1 | 376 | 134 | 0.01 | 242 | 100 |
| G6 vs G2 | 97 | 141.5 | 0.82 | none | none |

- **Prediction:** an excess for both control contrasts, each above its run 1
  excess and passing the rule, and no excess for G6 vs G2. **Held on every
  part.**
- Most of these windows are higher in infected fish (477 of 556 and 301 of
  376), and the whole excess disappears in Model A. The same pattern holds at
  10+ reads (571 and 404 against medians of 164.5 and 150).
- **Depth curve** (Model B thinned, 20 permutations each): at run 1 depth the
  control contrasts exceed the permutation median by 26 (p = 0.10) and 34
  windows (p = 0.05); at half of run 1 depth, by 4 or fewer. The curve from
  run 1 extrapolated correctly.

**Reading.** H3 confirms that the infection effect becomes easier to see with
depth, and H2 says what that effect is: the uniform genome-wide shift, visible
window by window. Deeper sequencing adds confidence in the shift. It has not
produced, and on this evidence will not produce, specific differentially
methylated loci — and it remains useless for the G6 vs G2 question.

## H4: the antiviral gene set failed

The list was fixed before testing: 335 genes covering interferon pathways, RNA
sensing, MHC class I and the IPNV resistance locus on ssa26, as committed
2026-11-28 and left unchanged by decision when the pre-registration was frozen.

- **All genes and promoters** (51,045 genes and 52,870 promoters tested, 100
  permutations): no contrast beyond chance in either model. Closest is genes in
  Model A for G6 vs G2, 45 against a median of 17 (p = 0.13).
- **The run 1 hint did not replicate.** Interferon gene bodies in G6 vs G2
  gave p = 0.22 in Model A, against 0.01–0.02 in run 1. The pre-registration
  required p < 0.05 in the same direction in Model A to count as replicated.
  It fails, and it fails in all three sensitivity versions too (p 0.17–0.34).
- **Set level:** 3 of 84 tests below 0.05, where about 4 are expected by
  chance.
- **Three candidate genes, not predicted.** Three list genes pass within-list
  FDR for G6 vs G2 in both models: interferon a3 (4.9 points higher in G6),
  tapasin-related protein (4.6 points lower in G6), and interferon regulatory
  factor 2-binding protein 1-like, where G2 is the low group (58.4% against
  62.6% in G1 and 64.7% in G6). The pre-registration made no single-gene
  prediction, so these are candidates to carry forward, not results. Interferon
  a3 survives all three sensitivity versions; the other two do not survive the
  duplication covariate.

## H5: genetic group dominates

In Model A, genetic group accounts for **9,390 windows** at FDR 0.05, against
174–268 for any treatment contrast and 159 for sex. Run 1: 3,351 against
245–316. The gap widened with depth, which is what a real effect does while
chance-level counts stay put.

The two groups of nine fish come from the run 1 genotypes; genotypes were not
recalled on v2, as the pre-registration allows. They are uneven across
treatments (group A has 2, 3 and 4 fish in G1, G2 and G6; group B has 4, 3 and
2, with `G1_HK5` in B), so genetic group stays in every model.

## Sensitivity analyses

Pre-registered: (1) with `G1_HK5` included, (2) without the SNP mask, (3) with
duplication rate as a covariate, (4) Model A with the run 1 overall
methylation. A result is robust if its pass/fail outcome is the same in 1–3.

| Hypothesis | Verdict |
|---|---|
| H1 global shift | **Robust.** 0.60 points masked (p = 0.003), 1.05 with `G1_HK5` (p = 0.0007), 0.58 with duplication rate (p = 0.047). |
| H2 no locus signal | **Not robust.** See below. |
| H3 depth and the shift | **Robust.** Control contrasts pass and G6 vs G2 fails in all three versions. |
| H4 antiviral set | Fails in every version. |

**The one failure of robustness.** With duplication rate in Model A, G2 vs G1
and G6 vs G1 still do not pass (p = 0.16 and 0.50), but **G6 vs G2 does**: 430
windows against a median of 242, 1 of 100 shuffles as high, p = 0.02. This is
the only version in which any contrast passes H2.

It is very unlikely to be biology. Duplication rate is much higher in G2, and
group, genetic group and sex together explain **52.2%** of its variance
(`R² = 0.522`; adding `dup_v2` to Model A raises the G2 VIF to 3.68 and
inflates contrast variance to 2.23×, 1.70× and 1.85× vs Model B), so putting
it in the model partly removes the G2 label. The exact same collinearity
mechanism operates in reverse for `global_meth_v2` in Model A (R² = 0.482;
1.75× and 1.68× variance inflation for G2 vs G1 and G6 vs G1), which is why
H2 was also checked with a fixed offset, which avoids it (no contrast is
clearly beyond chance there either). The
G6 vs G2 windows from the duplication model are reported as a sensitivity
result, not as a finding. **Duplication rate and the G2 label cannot be
separated in this design**, which is a design limitation worth stating in any
write-up.

Versions 1, 2 and 4 change nothing: with `G1_HK5` included, no contrast passes
Model A (p 0.27–0.88); without the SNP mask, none passes (p 0.17–0.48); with
the run 1 overall methylation, none passes (p 0.13–0.63). Under Model B the
control contrasts pass in every version.

## Exploratory analyses

All labelled exploratory; none was pre-registered as confirmatory.

- **Single CpGs.** Model A at the 8.89 M CpGs with 5+ reads in all 17
  libraries (median 13 reads), against 19 permutations. Counts at FDR 0.05:
  G2 vs G1 4 (p = 0.85), G6 vs G1 26 (p = 0.25), G6 vs G2 27 (p = 0.20).
  Nothing beyond chance. The permutation spread is wide (up to 175 CpGs),
  which is the clearest statement yet that nominal FDR at single CpGs means
  little here.
- **Regions (DSS `callDMR`).** 0, 2 and 1 regions for the three contrasts,
  against permutation medians of 0 and maxima of 4 to 8. Nothing beyond
  chance. There are no differentially methylated regions to report.
- **Variability between fish.** Excess variance is slightly *lower* in
  infected fish (infected minus control p = 0.03, G2 vs G1 p = 0.05), where
  run 1 found nothing (p = 0.46). The effect is tiny — mean excess SD 3.16
  points in G1 against 3.02 and 3.03 — and in the opposite direction to the
  usual expectation that infection increases variability. Treat as a
  curiosity, not a finding.
- **Sex.** 159 sex-associated windows in Model A, below the median of 195 from
  100 sex shuffles (p = 0.82). No sex signal beyond chance, as in run 1. Sex
  is unbalanced across groups (6 males: 3 in G1, 1 in G2, 2 in G6) and stays in
  every model for that reason.

## Reference head kidney methylome

Pooled over the 17 libraries other than `G1_HK5`:

| | v2 | Run 1 |
|---|---|---|
| CpGs with 10+ reads | 43.0 M (88%) | 39.0 M (80%) |
| Mean depth of covered CpGs | 108× | 37× |
| Overall methylation | 84.73% | 84.6% |
| High / intermediate / unmethylated | 83% / 12% / 5% | 81% / 13% / 5% |

- **Genes.** Methylation falls to 16% just downstream of the start of
  protein-coding genes and recovers to about 88% in gene bodies. Protein-coding
  promoters have a median of 41% and gene bodies 84%; across all biotypes the
  promoter median is 62%, because tRNA, rRNA and snoRNA promoters are nearly
  fully methylated.
- **Low-methylation regions.** 29,836 unmethylated regions (median 48 CpGs,
  1.6 kb, 73% in promoters, 68% within 1 kb of a TSS) and 51,945
  low-methylated regions (median 10 CpGs, 415 bp, mostly distal). Their levels
  are the same in all three groups, as the uniform shift implies.

Per-CpG tables, browser tracks, per-gene values and region calls are on
gannet. This is the basis for the data note, and it is the part of the project
that stands on its own regardless of how the infection question resolves.

## What these data cannot show

- **Moderate or cell-subset-diluted differentially methylated loci.** With only
  5 control fish (after excluding `G1_HK5`), empty `genetic_group × sex_sdY`
  cells (0 G2 males in group A, 0 G6 males in group B), and Model A's
  1.68–1.75× collinearity variance inflation for the control contrasts, these
  data rule out large, uniform locus effects across all fish but are
  underpowered for moderate or cell-type-restricted differences.
- **Why the shift exists.** Cell composition, handling/batch, and subtle
  library/DNA-quality differences (tracking the r = −0.52 mapping-rate
  correlation) cannot be separated here. DNA fragment length has been ruled
  out as that quality difference.
- **G2-specific effects independent of library duplication.** The two are
  confounded.
- **The virus itself.** IPNV is an RNA virus; these are DNA libraries.

## Decisions and open questions

1. **Sequencing deeper again is not supported.** The run 1 depth curve was
   used to argue for more sequencing, and it predicted correctly — and H2
   shows most of the extra windows disappear once the shift is modelled. More
   of the same libraries buys more confidence in a shift that is already
   significant, not more biological replicates.
2. **Low-cost computational follow-ups on the existing data — done
   2026-12-21:**
   - Fixed-offset window test (`GLOBAL_OFFSET=global_meth_v2`): H2 stays
     null for G2 vs G1; the Model B `|diff| ≥ 10` excess mostly disappears
     and loses its positive skew. G6 vs G1 keeps a weak, balanced excess
     (p = 0.03), an exploratory hint only (see H2).
   - Fragment length across G1, G2 and G6: no group difference in median,
     no link to overall methylation, mapping rate or duplication; G6 has
     slightly more short fragments (see H1). Fragmentation does not explain
     the shift, the mapping-rate correlation or G2 duplication.
3. **Questions for the collaborators**, in order of what they would change:
   - Were control and infected fish sampled, extracted or prepared in separate
     batches, and did DNA yield/integrity or input mass differ by group?
     **This decides how H1 is read, and H1 is the headline result.**
   - Are the two genetic groups families or strains?
   - Do RNA-seq or qPCR data exist for the same fish? Expression would give the
     cell-composition explanation a direct test.
   - Was anything different about the fish or sample behind `G1_HK5`?
   - Tank per group, mock challenge for G1, IPNV strain and dose, and whether
     G6 fish still carried virus before the seawater challenge.
4. **The antiviral gene list** has still not been reviewed by the
   collaborators. A revised list can be retested in minutes, as an exploratory
   analysis — the pre-registered test is spent.
