# A head kidney DNA methylome of Atlantic salmon on the Ssal_v3.1 assembly

*Draft data note, started 2026-12-01, updated 2026-12-20 to the combined data
of both sequencing runs (v2). Authors, affiliations, ethics and sample details
are still to be filled in; see "To complete" at the end.*

## Abstract

Head kidney is the main haematopoietic and lymphoid organ of salmonids and a
central tissue in their response to viral infection. We describe a
whole-genome bisulfite sequencing (WGBS) methylome of Atlantic salmon
(*Salmo salar*) head kidney on the current reference assembly, Ssal_v3.1.

- **Samples:** eighteen fish from an infectious pancreatic necrosis virus
  (IPNV) challenge study, each sequenced in two runs to about 6× per CpG.
- **Pooled methylome:** pooling 17 of the libraries gives reads at 46.3
  million of the genome's 49.0 million CpGs (94.6%). Of these, 43.0 million
  have ten or more reads (87.8%) and 40.9 million have twenty or more
  (83.5%); mean depth over covered CpGs is 107.8×.
- **Overall level:** CpG methylation is 84.7%. Of CpGs with ten or more
  reads, 83% are highly methylated, 12% intermediate and 5% unmethylated.
- **Genes:** methylation falls from about 81% several kilobases away to 16%
  just downstream of the start of protein-coding genes. Promoters have a
  median of 41% and gene bodies 84%.
- **Low-methylated regions:** segmentation finds 29,836 unmethylated regions
  (UMRs), mostly at gene starts, and 51,945 low-methylated regions (LMRs),
  mostly in gene bodies and between genes. 55% of protein-coding promoters
  overlap a UMR.
- **Files provided:**
  - per-CpG counts for the whole set, the reference pool and each
    treatment group;
  - genome browser tracks;
  - promoter and gene body methylation for 65,350 annotated genes;
  - UMR and LMR coordinates with annotation;
  - a list of 335,288 CpGs that are polymorphic in these fish.

## Background

Reference methylomes for salmonids exist for few tissues, and most were
built on earlier assemblies. A tissue methylome on the current assembly is
useful in three ways:

- **Interpreting future studies:** it shows where methylation is typically
  low or variable.
- **Choosing targets:** it helps choose regions for targeted assays.
- **Genome biology:** it supports comparisons of duplicated genes from the
  salmonid whole-genome duplication.

The data come from a study of the head kidney response to IPNV. That study
found no locus-level treatment effect, at windows, genes, promoters or
single CpGs, at either of the depths it reached. It did find a uniform shift
of about 0.6 points in overall methylation in infected fish. So pooling
across treatments gives a deep, treatment-independent reference, which
per-group pools allow users to check.

## Methods

### Fish and samples

- **Groups:** 18 fish in three groups of six:
  - uninfected controls (G1);
  - IPNV infection in seawater at 54 days post-start (G2);
  - IPNV infection in fresh water on day 1 and reinfection in seawater at
    day 54 (G6).
- **Rearing:** all fish moved from fresh water to seawater at day 40.
- **Sampling:** head kidney was sampled 14 days after the seawater
  challenge, on day 68.
- **Sex:** called from reads at the sex-determining gene *sdY*, giving 6
  males and 12 females.
- **Genetic structure:** genotypes called from the bisulfite reads divide
  the fish into two genetic groups of nine.

*To complete: source population, rearing conditions, IPNV strain and dose,
euthanasia and dissection, ethics approval.*

### Library preparation and sequencing

- **Kit and conversion:** Accel-NGS Methyl-Seq libraries with EZ DNA
  Methylation-Gold bisulfite conversion.
- **Sequencing:** Macrogen, paired-end 2 × 151 bp, in two runs of the same
  18 libraries: order HN00292532 (all 18 on one flowcell and lane) and
  order HN00295877 (likewise one flowcell and lane). The second run added
  about twice the read pairs of the first, giving about three times the
  depth in total.
- **Combining the runs:** reads from both runs were aligned together per
  library and deduplicated jointly, because 1.74% of alignments in a pilot
  library were duplicates across runs and would otherwise have been counted
  twice. The runs agree: per-CpG methylation correlates at 0.71–0.76
  between runs where both have five or more reads, which is about what read
  sampling alone allows, and genotype comparison confirms that each library
  is the same fish in both runs. Run 2 reads 0.12–0.27 points higher than
  run 1 in every library, and makes up 63–74% of each library, so the
  between-run offset moves libraries relative to each other by at most about
  0.02 points.

### Read processing

All steps ran on the UW Hyak cluster, using the scripts in the project
repository (code availability below). The combined analysis uses the same
settings as the first run throughout, selected with `RELEASE=v2`.

- **Trimming** (cutadapt 5.2):
  - Remove Illumina adapters from both reads.
  - Quality-trim 3' ends with NextSeq-aware trimming at Q20.
  - Remove the first 15 bases of read 2 and the last 15 bases of read 1,
    which carry the adaptase tail of the Accel kit.
  - Discard pairs with a read shorter than 20 bases.
- **Alignment** (Bismark v0.24.2 with Bowtie 2, directional):
  - Genome: Ssal_v3.1 (GCF_905237065.1).
  - Settings: `--score-min L,0,-0.2`, maximum fragment length 1,000 bp,
    no mixed or discordant pairs.
  - Run in chunks of 10 million pairs.
- **Deduplication:** `deduplicate_bismark` across all chunks of a library,
  both runs together.
- **Methylation calls** (`bismark_methylation_extractor`):
  - Settings: `--no_overlap`, ignoring the first 3 bases of read 1 and 9
    bases of read 2. These were chosen from M-bias plots, which showed
    residual adaptase signal confined to the first 9 bases of read 2, and
    the M-bias profile is the same in both runs.
  - A genome-wide cytosine report, with the two strands of each CpG then
    merged (`coverage2cytosine --merge_CpG`).

### Pooled methylome

- **Pools:** methylated and total read counts were summed per CpG over five
  pools:
  - all 18 libraries;
  - the reference pool, all libraries except `G1_HK5`;
  - each treatment group of six, without `G1_HK5`.
- **Why `G1_HK5` is left out:** it is 2.8–3.5 points less methylated than
  the others on every chromosome (81.7% against 83.8–85.5%), while its
  conversion, depth and mapping are ordinary. It is the least methylated
  library in each sequencing run taken alone, so this is a property of the
  sample rather than of a run.
- **Browser tracks:** bedGraph tracks give percent methylation at CpGs with
  five or more reads.
- **Gene and promoter features:**
  - Taken from the NCBI annotation of Ssal_v3.1 (65,350 genes).
  - A promoter is defined as 1,000 bp upstream to 200 bp downstream of the
    annotated gene start, on the gene's strand.
  - Promoter and gene body methylation are reported where the pooled
    feature has 50 or more reads.
- **Methylation profiles** (protein-coding genes, reference pool):
  - around the gene start, in 100 bp bins out to 5 kb on either side;
  - along gene bodies scaled to 50 bins.

### Polymorphic CpGs

At a C/T or G/A variant, bisulfite reads cannot tell the alternative allele
from an unmethylated cytosine. Variants were therefore called with bcftools
from strand-separated reads:
- C-reference sites were read only from reads of the bottom strand.
- G-reference sites were read only from reads of the top strand.
- Calls are biallelic SNPs with QUAL ≥ 30, from all 18 fish jointly.

Every CpG whose C or G is at a SNP position was flagged. The SNP list is the
one called from the first run (2.71 million positions); variants were not
recalled on the combined data, so the flagged set is a floor rather than a
complete catalogue of polymorphic CpGs in these fish.

### Unmethylated and low-methylated regions

Regions were called on the reference pool, following the approach of
MethylSeekR (Burger et al. 2013), in base R:
- **Input:** 42.69 million CpGs with ten or more reads, with polymorphic
  CpGs removed.
- **Smoothing:** methylation at each CpG was pooled with its two neighbours.
  Neighbours more than 1 kb away were not used, and such a gap ends a
  region.
- **Candidates:** runs of consecutive CpGs with smoothed methylation below
  50%.
- **Minimum size:** the smallest number of CpGs for which runs in data with
  methylation shuffled among CpGs of the same chromosome (three shuffles)
  number at most 5% of the real ones. That was 6 CpGs (FDR 3.4%).
- **Classes:** regions with 30 or more CpGs are UMRs and the rest LMRs, as
  in MethylSeekR. CpGs here are those that passed the read filter, now about
  88% of all CpGs, so the classification is less sensitive to coverage than
  it was at the first run's depth.
- **Annotation:** overlap with protein-coding promoters (as above), then
  gene bodies, otherwise intergenic; distance from the region centre to the
  nearest protein-coding gene start; and pooled methylation per treatment
  group.
- Partially methylated domains were not modelled. Only 5% of CpGs are below
  20% methylation, as in tissues without them.

## Data records

All files are on the Roberts Lab gannet server under
`https://gannet.fish.washington.edu/v1_web/project-ssal-ipn/output/v2/`.
(The same paths under `output/` hold the first run's versions, which these
supersede.) CpG coordinates in the tables are 1-based positions of the C on
the forward strand. bedGraph files are 0-based, half-open, and span the two
bases of the CpG.

| File | Content |
|---|---|
| `methylome/pooled-cpg.tsv.gz` (630 MB) | Every CpG with reads: chromosome, position, then methylated and total reads for all, ref, G1, G2, G6 |
| `methylome/ref.CpG.bedGraph.gz` (349 MB) | Percent methylation, reference pool, CpGs with ≥ 5 reads |
| `methylome/G1.CpG.bedGraph.gz`, `G2…`, `G6…` | The same per treatment group |
| `methylome/gene-methylation.tsv.gz` | Per gene: coordinates, biotype, description, promoter and gene body reads, CpGs and methylation |
| `methylome/coverage.tsv` | CpGs with reads at 1, 5, 10 and 20 or more reads, mean depth and methylation, per pool |
| `methylome/methylation-classes.tsv`, `methylation-histogram.tsv` | Distribution of CpG methylation per pool |
| `methylome/biotype-summary.tsv` | Promoter and gene body methylation by gene biotype |
| `methylome/profile-gene-start.tsv`, `profile-gene-body.tsv` | Methylation profiles around gene starts and along gene bodies |
| `methylome/methylome.pdf` and PNGs | Figures |
| `methylome/regions/regions.tsv.gz` | UMRs and LMRs: chromosome, start (0-based), end, class, CpGs, length, pooled methylation (ref, G1, G2, G6), annotation, nearest protein-coding gene and distance to its start |
| `methylome/regions/regions.bed.gz` | The same regions as BED for genome browsers (name = class, score = methylation × 10) |
| `methylome/regions/summary.tsv`, `fdr.tsv`, `promoters.tsv` | Region summary by class, FDR by minimum size, promoter overlap |
| `geno/snp-mask/polymorphic-cpgs.tsv.gz` | 335,288 CpGs at SNP positions: chromosome, C position, libraries with reads, pooled methylation |
| `methylation/<library>.CpG.CpG_report.merged_CpG_evidence.cov.gz` | Per-library strand-merged CpG counts, both runs |
| `dedup/<library>.deduplicated.bam` | Per-library deduplicated alignments, both runs |

Chromosomes ssa01 to ssa29 are RefSeq accessions NC_059442.1 to NC_059470.1,
in order.

*To complete: deposit raw reads in SRA, both runs, and processed files in GEO
or a similar archive with a persistent identifier.*

## Technical validation

### Per library

| Measure | Range over 18 libraries |
|---|---|
| Read pairs kept after trimming | 97.6–98.9% |
| Pairs mapped uniquely | 70.5–73.9% |
| Duplicate alignments | 14.2–24.4% |
| Non-CpG methylation (conversion failure) | 0.8–1.1% |
| CpG methylation | 83.8–85.3%, except `G1_HK5` at 81.5% |
| Mean depth per CpG, strands merged | 5.3–6.6× |
| CpGs with ≥ 1 read | 81.7–85.3% |
| CpGs with ≥ 5 reads | 43.7–54.2% |
| CpGs with ≥ 10 reads | 17.7–25.2% |

- **Conversion:** about 99% in every library, with no difference between
  groups. About 1% of unmethylated cytosines read as methylated, so every
  methylation value carries a small upward bias of that size.
- **Batch:** each run put all 18 libraries on one flowcell and lane, and
  read quality is uniform within and between runs.
- **Duplication:** higher in the combined data than in either run alone, as
  expected when the same libraries are sequenced twice, and higher in the G2
  libraries (mean 21.1%) than in G1 (17.1% without `G1_HK5`) and G6 (16.7%).
  Higher duplication lowers unique depth and, in WGBS, can accompany lower DNA
  input or greater fragmentation that may subtly bias CpG methylation upward.
  Here duplication correlates weakly with overall methylation (r = +0.31,
  p = 0.22) and has no independent slope once group, genetic group, sex, depth
  and conversion are in the model (slope +0.011, p = 0.78), though G2's
  duplication cannot be separated from the G2 group label. Fragment length,
  measured from every read pair, does not differ by group in median (G1 293,
  G2 283, G6 281 bp) and is unrelated to duplication, mapping rate or overall
  methylation.

### Pooled coverage and methylation

| Pool | CpGs with reads | ≥ 10 reads | ≥ 20 reads | Mean depth | CpG methylation |
|---|---|---|---|---|---|
| Reference (17 libraries) | 46.33 M (94.6%) | 43.03 M (87.8%) | 40.94 M (83.5%) | 107.8× | 84.73% |
| All 18 | 46.38 M | 43.15 M | 41.18 M | 114.2× | 84.55% |
| G1 (5 libraries) | 45.16 M | 37.58 M | 27.90 M | 33.3× | 84.30% |
| G2 | 45.33 M | 38.77 M | 30.70 M | 38.4× | 84.94% |
| G6 | 45.30 M | 38.61 M | 30.01 M | 38.6× | 84.89% |

The genome has 49.0 million CpGs. Of reference-pool CpGs with ten or more
reads, 82.9% are above 80% methylation, 11.9% are between 20% and 80%, and
5.2% are below 20%. The three treatment pools have the same shape: 80–82%
high, 12.7–14.3% intermediate and 5.3% low. Their slightly larger intermediate
fraction is what lower depth produces.

### Expected features of a vertebrate methylome

- **Around gene starts:** methylation is 81.5% at 5 kb upstream and 84.5%
  at 5 kb downstream of protein-coding gene starts. It falls to 16.1% in the
  100 bp just downstream of the start.
- **Along gene bodies:** methylation is 32% in the first 2% of the gene,
  81% by 9%, and 87–88% through the rest of the body, easing to 87% at the
  3' end.
- **Promoters of protein-coding genes** (42,033 with ≥ 50 reads):
  - 29.5% are unmethylated (below 20%), 48.7% intermediate and 21.8% high;
    the median is 41.3%.
  - Their gene bodies have a median of 83.7%.
  - Promoter and gene body methylation are weakly related (Spearman
    r = 0.29).
- **Other biotypes:** promoters of tRNA, rRNA, snRNA, snoRNA and pseudogene
  loci are mostly highly methylated (medians 85–90%). Many of these are
  multicopy and some may be inactive copies.

### Unmethylated and low-methylated regions

| | Regions | Median CpGs | Median length | Total | Median methylation | At a protein-coding promoter | Gene body | Intergenic | Within 1 kb of a gene start |
|---|---|---|---|---|---|---|---|---|---|
| UMR | 29,836 | 48 | 1,643 bp | 59.0 Mb | 5.0% | 72.7% | 12.6% | 14.7% | 68.0% |
| LMR | 51,945 | 10 | 415 bp | 26.9 Mb | 20.8% | 13.5% | 44.6% | 41.9% | 14.3% |

- **UMRs** behave like CpG-island promoters: 82% are below 10%
  methylation, and most sit at gene starts.
- **LMRs** behave like distal regulatory elements: they are small and
  partly methylated (56% between 10% and 30%), and mostly in gene bodies or
  between genes.
- **Promoters:** of 43,005 protein-coding promoters, 55.2% overlap a UMR,
  and 70.2% overlap a UMR or an LMR.
- **Coverage:** the regions cover 86 Mb, about 3% of the genome.
- **Treatment groups:** mean methylation in the regions is the same in G1,
  G2 and G6 (UMRs 6.71%, 6.71% and 6.69%; LMRs 21.2%, 21.3% and 21.0%), so
  the regions do not depend on group.

The segmentation is close to the first run's, which is the clearest evidence
that it is stable: at a third of the present depth it gave 28,660 UMRs and
48,161 LMRs with the same median sizes and the same annotation split. The
extra regions found here are mostly ones that previously fell below the
read filter.

### Polymorphic CpGs

- **Size of the set:** 2.71 million SNP positions, called from the first
  run; 335,288 CpGs with reads sit on one.
- **Share per library:** these CpGs are 0.78–0.79% of CpGs and 0.90–0.92%
  of reads in each library.
- **They behave like SNPs:** they read 49–52% methylated against 82–85% for
  all CpGs, as expected when a C>T allele reads as unmethylated cytosine.

## Usage notes

- **Pooled values average over fish, sexes and treatments.**
  - Infected fish are about 0.6 points more methylated overall than
    controls, uniformly across the genome.
  - The per-group pools let users check whether a region of interest
    depends on group.
- **Mask polymorphic CpGs:** use `polymorphic-cpgs.tsv.gz` to remove them
  before calling regions or comparing alleles (the regions provided here
  already exclude them). A CpG reading near 50% may be heterozygous for a
  C>T variant rather than hemi-methylated. The list comes from the first
  run's variant calls, so it is not exhaustive.
- **Genetic structure:** the fish come from two genetic groups, which is the
  largest source of methylation variation between individuals in these
  data, by an order of magnitude over treatment.
- **Per-library depth:** at 5.3–6.6× per CpG, 44–54% of CpGs have five or
  more reads in a given library, which supports single-CpG work in pools and
  in well-covered features but not confident per-fish calls at an arbitrary
  CpG. The study these libraries come from used 1 kb windows, genes and
  promoters for its per-fish comparisons.
- **Conversion bias:** values carry the ~1% upward bias from incomplete
  conversion.
- **Mixed tissue:** head kidney is a mixture of haematopoietic, lymphoid and
  endocrine cells. The methylome reflects that mixture.

## Code availability

All scripts are in https://github.com/sr320/project-ssal-ipn (`code/`). The
combined-run outputs described here were produced by running them with
`RELEASE=v2`, which `code/00-config.sh` resolves to both sequencing runs and
the `output/v2/` paths:
- `04-trim-align-dedup.sh` and `05-extract.sh`: read processing.
- `18-run-agreement.sh` and `18-run-agreement.R`: agreement between the two
  sequencing runs.
- `10-features.sh`: gene and promoter features.
- `14-pool-methylome.sh` and `14-methylome-summary.R`: pooling and summaries.
- `12-genotypes.sh`, `12b-call-variants.sh` and `16-snp-mask.sh`:
  polymorphic CpGs.
- `17-low-meth-regions.sh` and `17-low-meth-regions.R`: UMRs and LMRs.

Tools ran in the Roberts Lab bioinformatics container on UW Hyak.

## To complete

1. Authors, affiliations, funding and the ethics statement.
2. Sample provenance: population, rearing, challenge details and dissection.
3. Archive deposits: SRA for raw reads of both runs, and GEO or similar for
   processed files. Replace the gannet links with accessions.
4. Analyses listed in the plan but not yet run. Any of these would
   strengthen the note:
   - promoter and gene body methylation of duplicated gene pairs from the
     salmonid whole-genome duplication (needs a list of ohnolog pairs);
   - methylation of repeats (needs a repeat annotation for Ssal_v3.1);
   - bigWig versions of the tracks;
   - recalling variants on the combined data, which would complete the
     polymorphic-CpG list.
5. A choice of journal (for example *Scientific Data*, *GigaByte* or *Data
   in Brief*), and the formatting and figures it requires.
