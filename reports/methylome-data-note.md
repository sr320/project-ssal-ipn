# A head kidney DNA methylome of Atlantic salmon on the Ssal_v3.1 assembly

*Draft data note, started 2026-12-01. Authors, affiliations, ethics and
sample details are still to be filled in; see "To complete" at the end.*

## Abstract

Head kidney is the main haematopoietic and lymphoid organ of salmonids and a
central tissue in their response to viral infection. We describe a
whole-genome bisulfite sequencing (WGBS) methylome of Atlantic salmon
(*Salmo salar*) head kidney on the current reference assembly, Ssal_v3.1.

- **Samples:** eighteen fish from an infectious pancreatic necrosis virus
  (IPNV) challenge study were sequenced individually at about 2× per CpG.
- **Pooled methylome:** pooling 17 of the libraries gives reads at 45.3
  million of the genome's 49.0 million CpGs (92.5%). Of these, 39.0 million
  have ten or more reads (80%), and mean depth over covered CpGs is 36.7×.
- **Overall level:** CpG methylation is 84.6%. Of CpGs with ten or more
  reads, 81% are highly methylated, 13% intermediate and 5% unmethylated.
- **Genes:** methylation falls from about 82% several kilobases away to 16%
  just downstream of the start of protein-coding genes. Promoters have a
  median of 40% and gene bodies 84%.
- **Low-methylated regions:** segmentation finds 28,660 unmethylated regions
  (UMRs), mostly at gene starts, and 48,161 low-methylated regions (LMRs),
  mostly in gene bodies and between genes. 54% of protein-coding promoters
  overlap a UMR.
- **Files provided:**
  - per-CpG counts for the whole set, the reference pool and each
    treatment group;
  - genome browser tracks;
  - promoter and gene body methylation for 65,350 annotated genes;
  - UMR and LMR coordinates with annotation;
  - a list of 335,240 CpGs that are polymorphic in these fish.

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
found no locus-level treatment effect at its sequencing depth. It did find a
uniform shift of about 0.6 points in overall methylation in infected fish.
So pooling across treatments gives a deep, treatment-independent reference,
which per-group pools allow users to check.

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
- **Sequencing:** Macrogen (order HN00292532), paired-end 2 × 151 bp,
  all 18 libraries on one flowcell and lane.
- **Yield:** 10.5–14.9 Gb per library.

### Read processing

All steps ran on the UW Hyak cluster, using the scripts in the project
repository (code availability below).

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
- **Deduplication:** `deduplicate_bismark` across all chunks of a library.
- **Methylation calls** (`bismark_methylation_extractor`):
  - Settings: `--no_overlap`, ignoring the first 3 bases of read 1 and 9
    bases of read 2. These were chosen from M-bias plots, which showed
    residual adaptase signal confined to the first 9 bases of read 2.
  - A genome-wide cytosine report, with the two strands of each CpG then
    merged (`coverage2cytosine --merge_CpG`).

### Pooled methylome

- **Pools:** methylated and total read counts were summed per CpG over five
  pools:
  - all 18 libraries;
  - the reference pool, all libraries except `G1_HK5`;
  - each treatment group of six, without `G1_HK5`.
- **Why `G1_HK5` is left out:** it is 2.8–3.5 points less methylated than
  the others on every chromosome (81.6% against 83.8–85.4%), while its
  conversion, depth and mapping are ordinary.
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

Every CpG whose C or G is at a SNP position was flagged.

### Unmethylated and low-methylated regions

Regions were called on the reference pool, following the approach of
MethylSeekR (Burger et al. 2013), in base R:
- **Input:** 38.6 million CpGs with ten or more reads, with polymorphic CpGs
  removed.
- **Smoothing:** methylation at each CpG was pooled with its two neighbours.
  Neighbours more than 1 kb away were not used, and such a gap ends a
  region.
- **Candidates:** runs of consecutive CpGs with smoothed methylation below
  50%.
- **Minimum size:** the smallest number of CpGs for which runs in data with
  methylation shuffled among CpGs of the same chromosome (three shuffles)
  number at most 5% of the real ones. That was 6 CpGs (FDR 2.3%).
- **Classes:** regions with 30 or more CpGs are UMRs and the rest LMRs, as
  in MethylSeekR. CpGs here are those that passed the read filter (about 80%
  of all CpGs), so regions near the cut-off could be classed differently at
  full coverage.
- **Annotation:** overlap with protein-coding promoters (as above), then
  gene bodies, otherwise intergenic; distance from the region centre to the
  nearest protein-coding gene start; and pooled methylation per treatment
  group.
- Partially methylated domains were not modelled. Only 5% of CpGs are below
  20% methylation, as in tissues without them.

## Data records

All files are on the Roberts Lab gannet server under
`https://gannet.fish.washington.edu/v1_web/project-ssal-ipn/output/`.
CpG coordinates in the tables are 1-based positions of the C on the forward
strand. bedGraph files are 0-based, half-open, and span the two bases of the
CpG.

| File | Content |
|---|---|
| `methylome/pooled-cpg.tsv.gz` (524 MB) | Every CpG with reads: chromosome, position, then methylated and total reads for all, ref, G1, G2, G6 |
| `methylome/ref.CpG.bedGraph.gz` (327 MB) | Percent methylation, reference pool, CpGs with ≥ 5 reads |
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
| `geno/snp-mask/polymorphic-cpgs.tsv.gz` | 335,240 CpGs at SNP positions: chromosome, C position, libraries with reads, pooled methylation |
| `methylation/<library>.CpG.CpG_report.merged_CpG_evidence.cov.gz` | Per-library strand-merged CpG counts |
| `dedup/<library>.deduplicated.bam` | Per-library deduplicated alignments |

Chromosomes ssa01 to ssa29 are RefSeq accessions NC_059442.1 to NC_059470.1,
in order.

*To complete: deposit raw reads in SRA and processed files in GEO or a
similar archive with a persistent identifier.*

## Technical validation

### Per library

| Measure | Range over 18 libraries |
|---|---|
| Read pairs kept after trimming | 97.8–99.0% |
| Pairs mapped uniquely | 70.1–73.5% |
| Duplicate alignments | 9.0–13.9% |
| Non-CpG methylation (conversion failure) | 0.8–1.1% |
| CpG methylation | 83.6–85.4%, except `G1_HK5` at about 81.5% |
| Mean depth per CpG, strands merged | 1.7–2.4× |
| CpGs with ≥ 1 read | 64–72% |

- **Conversion:** about 99% in every library, with no difference between
  groups. About 1% of unmethylated cytosines read as methylated, so every
  methylation value carries a small upward bias of that size.
- **Batch:** all libraries come from one flowcell and lane, and read
  quality is uniform.

### Pooled coverage and methylation

| Pool | CpGs with reads | ≥ 10 reads | ≥ 20 reads | Mean depth | CpG methylation |
|---|---|---|---|---|---|
| Reference (17 libraries) | 45.34 M (92.5%) | 38.97 M (79.5%) | 30.40 M (62.0%) | 36.7× | 84.6% |
| All 18 | 45.41 M | 39.38 M | 31.39 M | 38.9× | 84.4% |
| G1 (5 libraries) | 43.46 M | 21.17 M | 7.01 M | 11.7× | 84.2% |
| G2 | 43.71 M | 24.05 M | 9.22 M | 13.2× | 84.8% |
| G6 | 43.71 M | 23.43 M | 9.19 M | 13.2× | 84.7% |

The genome has 49.0 million CpGs. Of reference-pool CpGs with ten or more
reads, 81.3% are above 80% methylation, 13.4% are between 20% and 80%, and
5.4% are below 20%. The three treatment pools have the same shape: 79–81%
high, 15–16% intermediate and 5% low. Their slightly larger intermediate
fraction is what lower depth produces.

### Expected features of a vertebrate methylome

- **Around gene starts:** methylation is 81.5% at 5 kb upstream and 84.3%
  at 5 kb downstream of protein-coding gene starts. It falls to 15.9% in the
  100 bp just downstream of the start.
- **Along gene bodies:** methylation is 31% in the first 2% of the gene,
  82% by 10%, and 87–88% through the rest of the body, easing to 87% at the
  3' end.
- **Promoters of protein-coding genes** (41,481 with ≥ 50 reads):
  - 30.2% are unmethylated (below 20%), 48.6% intermediate and 21.2% high;
    the median is 40.2%.
  - Their gene bodies have a median of 83.6%.
  - Promoter and gene body methylation are weakly related (Spearman
    r = 0.29).
- **Other biotypes:** promoters of tRNA, rRNA, snRNA, snoRNA and pseudogene
  loci are mostly highly methylated (medians 85–89%). Many of these are
  multicopy and some may be inactive copies.

### Unmethylated and low-methylated regions

| | Regions | Median CpGs | Median length | Total | Median methylation | At a protein-coding promoter | Gene body | Intergenic | Within 1 kb of a gene start |
|---|---|---|---|---|---|---|---|---|---|
| UMR | 28,660 | 48 | 1,647 bp | 56.8 Mb | 4.8% | 73.6% | 12.3% | 14.1% | 68.7% |
| LMR | 48,161 | 10 | 424 bp | 25.4 Mb | 20.0% | 15.1% | 44.2% | 40.8% | 15.9% |

- **UMRs** behave like CpG-island promoters: 83% are below 10%
  methylation, and most sit at gene starts.
- **LMRs** behave like distal regulatory elements: they are small and
  partly methylated (56% between 10% and 30%), and mostly in gene bodies or
  between genes.
- **Promoters:** of 43,005 protein-coding promoters, 53.7% overlap a UMR,
  and 69.4% overlap a UMR or an LMR.
- **Coverage:** the regions cover 82 Mb, about 3% of the genome.
- **Treatment groups:** mean methylation in the regions is the same in G1,
  G2 and G6 (UMRs 6.41%, 6.43% and 6.39%; LMRs 20.4%, 20.5% and 20.2%), so
  the regions do not depend on group.

### Polymorphic CpGs

- **Size of the set:** 2.71 million SNP positions; 335,240 CpGs with reads
  sit on one.
- **Share per library:** these CpGs are 0.82–0.84% of CpGs and about 0.9%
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
  already exclude them). A CpG reading
  near 50% may be heterozygous for a C>T variant rather than
  hemi-methylated.
- **Genetic structure:** the fish come from two genetic groups, which is the
  largest source of methylation variation between individuals in these
  data.
- **Per-library depth:** about 2× is too low for single-CpG analysis in
  individual fish. Use windows, features or pools.
- **Conversion bias:** values carry the ~1% upward bias from incomplete
  conversion.
- **Mixed tissue:** head kidney is a mixture of haematopoietic, lymphoid and
  endocrine cells. The methylome reflects that mixture.

## Code availability

All scripts are in https://github.com/sr320/project-ssal-ipn (`code/`):
- `04-trim-align-dedup.sh` and `05-extract.sh`: read processing.
- `10-features.sh`: gene and promoter features.
- `14-pool-methylome.sh` and `14-methylome-summary.R`: pooling and summaries.
- `12-genotypes.sh`, `12b-call-variants.sh` and `16-snp-mask.sh`:
  polymorphic CpGs.
- `17-low-meth-regions.sh` and `17-low-meth-regions.R`: UMRs and LMRs.

Tools ran in the Roberts Lab bioinformatics container on UW Hyak.

## To complete

1. Authors, affiliations, funding and the ethics statement.
2. Sample provenance: population, rearing, challenge details and dissection.
3. Archive deposits: SRA for raw reads, and GEO or similar for processed
   files. Replace the gannet links with accessions.
4. Analyses listed in the plan but not yet run. Any of these would
   strengthen the note:
   - promoter and gene body methylation of duplicated gene pairs from the
     salmonid whole-genome duplication (needs a list of ohnolog pairs);
   - methylation of repeats (needs a repeat annotation for Ssal_v3.1);
   - bigWig versions of the tracks.
5. A choice of journal (for example *Scientific Data*, *GigaByte* or *Data
   in Brief*), and the formatting and figures it requires.
