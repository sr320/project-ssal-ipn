# Head kidney methylation after IPNV infection: results summary (run 1, archived)

> Archived. This is the run 1 summary (first sequencing run only, 1.7–2.4×
> per CpG), kept as the basis of the v2 pre-registration. The current
> summary, with both runs, is [results-summary.md](results-summary.md).

Atlantic salmon, whole-genome bisulfite sequencing, 18 fish. Status as of
2026-12-01. Details, figures and every table: the
[dashboard](https://sr320.github.io/project-ssal-ipn/) and
[plan/additional-analyses.md](../plan/additional-analyses.md).

## In brief

1. **Infected fish are about 0.6 points more methylated than controls, and
   the shift is uniform across the genome.** It is not a conversion artifact.
   A shift this even suggests a change in the mix of cell types in head kidney,
   or a difference in handling between groups. It does not look like
   regulation of particular genes.
2. **Genetic background is the largest source of variation.** The fish form
   two genetic groups of nine, and these groups account for more than ten
   times as many differing windows as treatment.
3. **At this depth there is no locus-level treatment effect.** Once the
   global shift is in the model and SNP-affected CpGs are removed, no
   contrast has more differentially methylated windows than label
   shuffles produce. Genes, promoters and a pre-specified antiviral gene set
   also show nothing beyond chance.

The pooled data also give a reference head kidney methylome that does not
depend on treatment. It is the most solid product of this data set.

## Design and data

| Group | Treatment | Fish |
|---|---|---|
| G1 | uninfected control | 6 |
| G2 | first IPNV infection in seawater (54 dpi) | 6 |
| G6 | infection in fresh water (day 1), reinfection in seawater (54 dpi) | 6 |

All fish moved to seawater at 40 dpi. Head kidney was sampled 14 days after
the seawater challenge. The three contrasts are:
- **G2 vs G1:** a primary infection in seawater.
- **G6 vs G1:** reinfection after an earlier freshwater infection.
- **G6 vs G2:** the effect of the earlier freshwater infection on the response
  to the same challenge.

The libraries are technically sound:
- 18 libraries from one flowcell and lane.
- 70–74% unique mapping and 9–14% duplicates.
- About 99% bisulfite conversion in every library, with no difference
  between groups.

The limit is depth: **1.7–2.4× per CpG per library**. Only 9–17% of CpGs
have five or more reads in a single library, so the analysis uses 1 kb
windows (1.34 million with 10 or more reads in every library), genes and
promoters instead of single CpGs.

One library, `G1_HK5`, is 2.8–3.5 points less methylated on every chromosome
(81.6% against 83.8–85.4%) for no known reason. It is left out of the
reference analyses.

## Finding 1: a uniform rise in methylation in infected fish

| Group | Mean CpG methylation |
|---|---|
| G1 (without `G1_HK5`) | 84.18% |
| G2 | 84.83% |
| G6 | 84.74% |

- **Size and significance:** infected minus control is **0.61 points**
  (label permutation p = 0.004). After adjusting for conversion, depth, sex
  and QC cluster (equivalent to genetic group once `G1_HK5` is out),
  p = 0.02. G2 and G6 do not differ (p = 0.66).
- **Not incomplete conversion:**
  - Non-CpG methylation is unrelated to the shift (slope 0.01, p = 0.99).
  - Unmethylated windows do not shift at all (6.04% in every group). These
    are the windows where unconverted cytosines would show most.
- **Uniform:**
  - Higher in infected fish on all 29 chromosomes (0.55 to 0.68 points).
  - Higher in gene bodies (0.60), in intermediate windows (0.64) and in
    highly methylated windows (0.60).
  - Promoters shift by about 1 point, but with more scatter (p = 0.10).
- **It accounts for the window signal:** with each library's overall
  methylation added to the window model, the excess of significant windows
  for G2 against control disappears.

**Reading.** A genome-wide shift of this kind fits a change in cell
composition of head kidney after infection, or a difference in how control
and infected fish were sampled or processed. These data cannot separate the
two. That would need cell-type reference methylomes, sorted cells, or
records of sampling and extraction batches.

## Finding 2: two genetic groups explain the main structure

- **Source of the variants:** variants called from the bisulfite reads
  themselves, reading C/T only from one strand and G/A only from the other.
- **Two groups of nine fish:**
  - Pairs within a group differ at 31–45% of sites, and pairs between
    groups at 46–52%, with no overlap.
  - The genetic axis tracks the second principal component of methylation
    (r = −0.78).
  - The groups match the methylation clusters for 17 of 18 fish.
- **Uneven across treatments:**

  | | Genetic group A | Genetic group B |
  |---|---|---|
  | G1 | 2 | 4 |
  | G2 | 3 | 3 |
  | G6 | 4 | 2 |

- **Size of the effect:** genetic group accounts for **3,351 windows** at
  FDR 0.05, against 245–316 for any treatment contrast. Genetic group is in
  every model.
- **Polymorphic CpGs checked:**
  - 2.71 million SNP positions were called genome-wide, and 335,240 CpGs
    with reads sit on a SNP.
  - They read 49–52% methylated against 82–85% overall, as C>T alleles
    should.
  - Earlier significant windows do not contain them more often than other
    windows (odds ratio 0.84–1.18, all p ≥ 0.16).

## Finding 3: no locus-level treatment effect at this depth

Windows at FDR 0.05 in the final model, against 20 label shuffles. The
model is group, genetic group, sex and overall methylation, without
`G1_HK5`, with polymorphic CpGs removed.

| Contrast | Observed | Median of shuffles | Shuffles as high |
|---|---|---|---|
| G2 vs G1 | 271 | 278 | 12 of 20 |
| G6 vs G1 | 316 | 250 | 3 of 20 |
| G6 vs G2 | 245 | 256 | 12 of 20 |

- **Calibration:** the nominal FDR is not calibrated here. About 250 windows
  per contrast pass with no treatment effect at all, so the lists of
  significant windows are mostly chance.
- **G6 vs G1:** this contrast had a weak excess before masking (339 against
  242). That excess is now within chance.
- **Larger units:** genes (47,585 tested) and promoters (41,431) also give
  counts within the range of shuffles in every contrast.
- **Antiviral gene set:**
  - The set was fixed before testing: 335 genes covering interferon
    pathways, RNA sensing, MHC class I, and the IPNV resistance locus on
    ssa26.
  - No gene passes within-list FDR in both models, and the set as a whole
    matches random gene sets.
  - The one hint is that interferon gene bodies in G6 vs G2 have slightly
    larger test statistics than random sets (p = 0.01–0.02). That is 6 of
    84 set tests below 0.05 where about 4 are expected, so it is not a
    result.
- **Variability between fish:** the same in all three groups (infected
  against control p = 0.46).
- **Sex:** 129 sex-associated windows, fewer than in every one of 20 sex
  shuffles.

## How depth limits this

The 0.77 million windows with 20 or more reads in every library were tested
at full depth and with reads thinned to a half and a quarter:

- **Against control:** the excess of windows over chance rises from about 3
  windows at a quarter depth, to 17 at half depth, to 77 at full depth.
- **G6 vs G2:** no excess at any depth.

Deeper sequencing of the same libraries could therefore detect locus-level
differences between infected and control fish. It is unlikely to help the
question of the earlier freshwater infection (G6 vs G2). This rests on one
thinning per depth, so extrapolating beyond the current depth is a guess.

## Reference head kidney methylome

Pooled over the 17 libraries other than `G1_HK5`:
- **Coverage:** 39.0 of 49.0 million CpGs (80%) have ten or more reads, and
  mean depth is 36.7×.
- **Overall level:** 84.6% methylated. Of the CpGs with ten or more reads,
  81% are high, 13% intermediate and 5% unmethylated.
- **Genes:** methylation falls to 16% just downstream of the start of
  protein-coding genes. Promoters have a median of 40% and gene bodies 84%.

Per-CpG tables, browser tracks and per-gene values are on gannet. This is
the basis for a data note.

## What these data cannot show

- **Differentially methylated sites or regions:** single-CpG calls per fish
  are not possible at this depth. Window lists at nominal FDR are mostly
  chance.
- **Cell composition versus methylation within cells:** these data cannot
  tell which one causes the global shift.
- **The virus itself:** IPNV is an RNA virus, and these are DNA libraries.

## Decisions and open questions

1. **Deeper sequencing:** decide whether to sequence deeper, and of which
   groups. The depth check supports it for infected against control only.
2. **Questions for the collaborators:**
   - Are the two genetic groups families or strains?
   - Were control and infected fish sampled, extracted or prepared in
     separate batches? This bears directly on Finding 1.
   - Was there anything different about the fish or sample behind
     `G1_HK5`?
   - Do RNA-seq or qPCR data exist for the same fish?
   - Tank per group, mock challenge for G1, IPNV strain and dose, and
     whether G6 fish still carried virus before the seawater challenge.
3. **Antiviral gene list:** it was written from the annotation and has not
   been reviewed by the collaborators. A revised list can be retested in
   minutes.
