# Head kidney methylation after IPNV infection: results summary (v2, both runs)

Atlantic salmon, whole-genome bisulfite sequencing, 18 fish, both sequencing
runs combined. Status as of 2026-12-20. Details, figures and every table: the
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
   the answer is negative.
3. **Without the shift in the model, both infected groups differ from control
   far beyond chance, and G6 vs G2 does not** — exactly as predicted, and with
   each excess well above its run 1 value. Read with the first two findings,
   this is the uniform shift seen window by window, not a set of specific loci.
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
21%) against about 17% in G1 and G6. This lowers depth but should not bias
methylation; it is one of the pre-registered sensitivity checks, and section
*Sensitivity analyses* below is where it matters.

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

**Reading, unchanged from run 1.** A shift this even fits a change in cell
composition of head kidney after infection, or a difference in how control and
infected fish were sampled or processed. Separating them needs cell-type
reference methylomes, sorted cells, or the collaborators' records of sampling
and extraction batches. This is the single most valuable missing piece of
information in the project.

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
locus-specific treatment signal once the genome-wide shift is accounted for.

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
group, genetic group and sex together explain 52% of its variance, so putting
it in the model partly removes the G2 label. The G6 vs G2 windows from that
model are reported as a sensitivity result, not as a finding. **Duplication
rate and the G2 label cannot be separated in this design**, which is a design
limitation worth stating in any write-up.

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

- **Differentially methylated loci.** Not at this depth, and the depth curve
  says more of the same sequencing will not change that: what grows with depth
  is the global shift.
- **Why the shift exists.** Cell composition against methylation within cells
  cannot be separated here.
- **G2-specific effects independent of library duplication.** The two are
  confounded.
- **The virus itself.** IPNV is an RNA virus; these are DNA libraries.

## Decisions and open questions

1. **Sequencing deeper again is not supported.** The run 1 depth curve was
   used to argue for more sequencing, and it predicted correctly — but H2 shows
   what the extra windows are. More of the same libraries buys more confidence
   in a shift that is already significant.
2. **Questions for the collaborators**, in order of what they would change:
   - Were control and infected fish sampled, extracted or prepared in separate
     batches? **This decides how H1 is read, and H1 is the headline result.**
   - Are the two genetic groups families or strains?
   - Do RNA-seq or qPCR data exist for the same fish? Expression would give the
     cell-composition explanation a direct test.
   - Was anything different about the fish or sample behind `G1_HK5`?
   - Tank per group, mock challenge for G1, IPNV strain and dose, and whether
     G6 fish still carried virus before the seawater challenge.
3. **The antiviral gene list** has still not been reviewed by the
   collaborators. A revised list can be retested in minutes, as an exploratory
   analysis — the pre-registered test is spent.
