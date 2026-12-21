# How the preliminary findings sit against published salmonid methylation work

Drafted 2026-12-20 against the run 1 results, and updated the same day against
the v2 results (`reports/results-summary.md`, both sequencing runs).

## Summary

Three of the four headline results from project-ssal-ipn have clear counterparts
in the published salmonid literature, and one does not. The pooled head kidney
methylome (84.7%) sits at the upper edge of published salmonid values but is not
anomalous. The null locus-level result was what the depth literature predicted at
1.7-2.4x per CpG, when it could still be read as "underpowered" rather than
"contradicted"; with the second sequencing run that reading no longer holds. At 5.3-6.6x per CpG, inside the range where published sensitivity curves rise, the
null persists at windows, genes, promoters and single CpGs under Model A, which
argues against large, widespread, fish-consistent locus effects of the 20–35%
magnitude reported by the published salmonid bacterial-challenge studies across
bulk tissue. However, with only 5 control fish (after excluding `G1_HK5`),
unbalanced genetic and sex strata (with empty cells), and Model A's 1.68–1.75×
collinearity variance inflation for the control contrasts, these data remain
underpowered for moderate or cell-subset-diluted effects rather than ruling out
locus-level regulation altogether.
The dominance of genetic background over treatment is consistent with trout work
on sources of methylation variation, though no salmonid infection study has
modelled it the way this project does. The uniform 0.6-point global rise in
infected fish has no published salmonid precedent, in either direction, and the
cell-composition explanation is a confounder the whole field acknowledges and
nobody has corrected for.

## Findings with published counterparts

### Reference methylome level

The pooled value of 84.7% CpG methylation in head kidney (84.6% on run 1 alone)
is a little above most
published salmonid tissue means, but within the spread the literature already
shows across tissues. Whole-genome bisulfite sequencing of Atlantic salmon distal
gut gave a mean of 77.5% across CpGs, with under 1% in other sequence contexts
([Hansen 2023](https://doi.org/10.1016/j.ygeno.2023.110629)), while fin tissue
assayed by reduced-representation sequencing averaged 81.79%
([Gutierrez-Rodriguez 2026](https://doi.org/10.1111/mec.70465), not read in
full). A multi-tissue salmon methylome preprint reported about 81% per sample
([Mohamed 2020](https://doi.org/10.1101/2020.08.28.272286), preprint, not read in
full), and sperm, at the top of the published range, came in near 89%
([Wellband 2021](https://doi.org/10.1093/g3journal/jkab353), not read in full).
Head kidney itself has not been characterised this way before, so there is no
tissue-matched benchmark; the closest is the P. salmonis study, where intragenic,
TTS and intergenic CpGs in head kidney and liver averaged 84.6 +/- 2.45%, with
promoter-TSS sites bimodal and about 39% of them below 25%
([Mukiibi 2022](https://doi.org/10.1016/j.ygeno.2022.110503), read as the 2021
preprint). That is the same figure this project reports, from a partly
overlapping set of genomic compartments, which is reassuring for the pooled
methylome as a data note. The gene-start profile reported here, dropping to 16%
just downstream of the TSS and recovering to 84% in gene bodies, matches the
shape described for salmon gut epithelium
([Katirtzoglou 2024](https://doi.org/10.1080/15592294.2024.2392049), not read in
full).

### Head kidney as the responsive tissue

The decision to sequence head kidney is well supported. In the only comparable
Atlantic salmon design, head kidney carried an order of magnitude more signal than
liver after bacterial challenge: 911 differentially methylated CpGs at 3 days and
813 at 9 days in head kidney, against 30 and 44 in liver
([Mukiibi 2022](https://doi.org/10.1016/j.ygeno.2022.110503)). Spleen in coho
salmon behaved similarly after the same pathogen
([Leiva 2021](https://doi.org/10.1080/15592294.2020.1864166)). So the absence of a
locus-level effect here is not a tissue-choice problem.

### Genetic background over treatment

That genetic group accounts for roughly ten times as many differing windows as any
treatment contrast is less surprising than it might look. In rainbow trout,
methylation marks laid down by an early thermal regime varied in magnitude with
the genetic line they were laid down in, which is the same ordering of effect
sizes ([Lallias 2021](https://doi.org/10.1080/15592294.2020.1834924), not read in
full). Work on a near-isogenic trout line shows the floor: even with genetic
variation minimised, thousands of variable methylation regions persist between
individuals raised identically, 4,908 in liver and 63,535 in hypothalamus at the
broader threshold, concentrated in promoters and first introns
([Lefort 2026](https://doi.org/10.1016/j.ygeno.2026.111211), read as the 2025
preprint). Between-fish methylation variance is large and structured, and the
project's decision to carry genetic group in every model is the right one.

Where this project diverges from the literature is that nobody else modelled it.
The P. salmonis study classified fish as resistant or susceptible from estimated
breeding values, which carries family structure implicitly, and found 113
differentially methylated CpGs in head kidney on that axis, fewer than on the
infection axis ([Mukiibi 2022](https://doi.org/10.1016/j.ygeno.2022.110503)); it
did not fit family as a covariate in the infection models. The coho study drew
fish from 35 full-sib families and did not analyse family effects
([Leiva 2021](https://doi.org/10.1080/15592294.2020.1864166)), and the
tenacibaculosis study did not model genetic background at all
([Hansen 2023](https://doi.org/10.1016/j.ygeno.2023.110629)). An unmodelled axis
that dominates the window counts here is a plausible contributor to the DMC
counts reported in those studies, which is worth saying explicitly if these data
go into a paper.

### Depth and the null result

The null locus-level result is what the depth literature predicts, and this is the
strongest alignment in the comparison. Sensitivity for region-level discovery
climbs steeply up to about 5-10x per sample and flattens above that; for
comparisons between closely related samples, 15x per sample is the recommendation
to hold a 20% false discovery rate, and a single replicate sequenced to 30x still
only reaches about 60% sensitivity, so replicates buy more than depth does
([Ziller 2014](https://doi.org/10.1038/nmeth.3152)). At 1.7-2.4x per CpG per
library this project sits below the point where that curve even begins to rise,
which is why 1 kb windows were necessary and why nominal FDR is uncalibrated here.

The published positive results all had much more read support per tested site.
The tenacibaculosis study ran 13.2x mean genome-wide coverage on 20 fish, filtered
at 5x, and recovered 19,012 differentially methylated cytosines and 89 regions
with a mean difference of 23% ([Hansen 2023](https://doi.org/10.1016/j.ygeno.2023.110629)).
The P. salmonis study used reduced-representation sequencing with a 10-read
minimum, concentrating depth on roughly 3.8 million CpGs per head kidney sample
([Mukiibi 2022](https://doi.org/10.1016/j.ygeno.2022.110503)), and the coho study
reported region-level differences of 25-90%, averaging about 35%
([Leiva 2021](https://doi.org/10.1080/15592294.2020.1864166)). Effects of that
size are not what this project is looking for: a 0.6-point shift is two orders of
magnitude smaller. Either the published effect sizes are inflated by liberal
thresholds and shallow replication, which the uncalibrated-FDR analysis here gives
reason to suspect, or IPNV at 14 days produces a genuinely weaker signal than
bacterial challenge at 3-15 days.

**The v2 data refine this, and point to replication and effect-size limits
rather than depth alone.** At 5.3-6.6x per CpG the project now sits inside the
range where Ziller's sensitivity curve rises, and the depth-thinning prediction
held exactly: the excess of windows over chance in Model B grew from 4 or fewer
at half run 1 depth, to about 30 at run 1 depth, to 404 and 242 at full v2
depth. Once each library's overall methylation is put in Model A, no contrast
beats its permutation distribution, at windows, at genes, at promoters, or at
single CpGs with a median of 13 reads. This argues against widespread,
consistent locus effects of the 20–35% size reported in the bacterial studies
(especially alongside the uncalibrated-FDR caveat above). At the same time,
with only 5 control fish after excluding `G1_HK5`, empty `genetic_group × sex`
strata (0 G2 males in group A, 0 G6 males in group B), and Model A's 1.68–1.75×
collinearity variance inflation for the control contrasts, the study cannot rule
out moderate or cell-type-restricted differences — and the Model B `|diff| ≥ 10`
excess (177 vs 63, p = 0.02; 160 vs 62, p = 0.01) turned out, in the
post-hoc fixed-offset check, to be mostly the uniform shift amplified at
noisy windows (81 vs 51, p = 0.099; 89 vs 46.5, p = 0.03, no longer skewed
toward higher methylation). A design matched
to those studies — more fish, not more reads per fish — is what the Ziller
analysis would recommend from here, and the sensitivity curve says replicates
buy more than depth in any case.

## Findings without published counterparts

### The uniform global shift

No salmonid infection study reports a genome-wide shift in overall methylation,
in either direction. The tenacibaculosis study found hypermethylation predominant
among its differentially methylated sites, 67% of 19,012, but reported no
genome-wide average per group and therefore no global shift
([Hansen 2023](https://doi.org/10.1016/j.ygeno.2023.110629)); the coho study
likewise reported a predominance of hypermethylation among its regions, with the
direction of individual sites oscillating across 1, 5 and 15 days
([Leiva 2021](https://doi.org/10.1080/15592294.2020.1864166)); and the Atlantic
salmon head kidney study reported site-level differences only
([Mukiibi 2022](https://doi.org/10.1016/j.ygeno.2022.110503)). A directional
tendency toward hypermethylation in infected fish is therefore the common thread,
and the 0.6-point rise is at least pointing the same way, but no published study
has measured the quantity this project measures.

The cell-composition explanation is untested in this literature rather than
contradicted. Both the tenacibaculosis and P. salmonis authors name bulk-tissue
cell heterogeneity as a limitation and neither corrected for it
([Hansen 2023](https://doi.org/10.1016/j.ygeno.2023.110629);
[Mukiibi 2022](https://doi.org/10.1016/j.ygeno.2022.110503)). Head kidney is the
haematopoietic organ, so its cell composition is exactly the thing an infection
would be expected to move, and salmon head kidney does show altered immune cell
markers and interferon signalling after IPNV challenge
([Robledo 2016](https://doi.org/10.1186/s12864-016-2600-y), not read in full).
This project is better placed than the published work to make that argument, and
it would be a contribution rather than a caveat if the sampling and extraction
batch records come back clean.

### Reinfection and priming

The G6 versus G2 contrast has essentially no salmonid precedent to align with.
Innate immune memory with an epigenetic basis is established in fish at the cell
level, in carp head kidney macrophages trained in vitro
([Petit 2019](https://doi.org/10.4049/jimmunol.1900137), not read in full), but no
salmonid study has asked whether a prior infection leaves a methylation imprint
detectable in bulk tissue after a second challenge. The null result here is
therefore uninformative about the field rather than at odds with it, and the
depth-thinning analysis showing no excess at any depth for this contrast is a
useful negative in its own right.

### IPNV specifically

The one IPNV methylation study is in vitro, promoter-targeted and early: rainbow
trout macrophage cells showed methylation changes around the IFN1 and IFNgamma2
promoters within 6 to 24 hours of infection, at individual CpG positions
([Manríquez 2023](https://doi.org/10.1016/j.fsi.2023.108947), not read in full).
If that is the shape of the IPNV response, it is fast, confined to small promoter
windows and probably over long before day 68. Sampling 14 days after the seawater
challenge may simply be past it. This is worth weighing against the decision on
deeper sequencing: more depth helps detect small differences, but it does not
recover a signal that has resolved. Environmental context matters too, since
temperature and salinity changed the salmon methylome response to parasite
infection ([Valenzuela-Muñoz 2024](https://doi.org/10.1016/j.fsi.2024.109692),
not read in full), and these fish moved from fresh water to seawater 28 days
before sampling.

## What this suggests for the project

The reference methylome is the solid product, as the results summary concludes,
and it fills a real gap: no head kidney methylome exists for this species on any
assembly. At v2 depth, with 88% of CpGs at ten or more reads and 108x mean depth
pooled, it is a better one than the run 1 version this review was first written
against.

For the infection question, the advice this review gave against the run 1 results
— sequence the infected-versus-control comparison deeper, leave G6 versus G2
alone — has now been taken and answered. The second half held: G6 versus G2 shows
nothing at any depth. The first half was followed and produced a clear negative:
more depth makes the global shift visible in more windows and produces no
locus-level signal. Further sequencing of these libraries is not what the
literature would now recommend; Ziller's own analysis puts replicates ahead of
depth, and more fish is the design that would match the studies reporting
positive results.

The global shift remains the most publishable novel claim, and it is now better
supported: 0.60 points with three times the depth, uniform across all 29
chromosomes, robust to every pre-registered sensitivity analysis. What decides
whether it survives is unchanged and is not a sequencing question. Asking whether
tissue was collected, extracted or prepared into separate batches by group is the
highest-value question remaining in the project.
