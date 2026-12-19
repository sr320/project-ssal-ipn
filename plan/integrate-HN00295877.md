# Integrating the second sequencing run (Macrogen HN00295877)

Written 2026-12-18. Status: steps 1 (staging) and 2 (raw QC) **done 2026-12-18**; step 4 scripts written and tested with fake tools; step 3 (pilot) ready to submit.

## What arrived

| | Run 1 (HN00292532) | Run 2 (HN00295877) | Combined |
|---|---|---|---|
| Delivered | 2026-11-26 | 2026-12-15 | |
| Libraries | 18 (G1, G2, G6 × HK1–HK6) | the same 18 names | 18 |
| Chemistry | PE 2×151, Accel-NGS Methyl-Seq, EZ Gold | identical | |
| Gb per library | 10.5–14.9 | 23.0–29.8 | 34–44 |
| Total sequence | 218 Gb | 489 Gb | 707 Gb |
| Compressed FASTQ | 85 GB | ~185 GB | ~270 GB |
| Read pairs per library | 34.7–49.2 M | 76.3–98.8 M | 111–144 M |
| Flowcell, lane | `25HFNYLT4`, lane 8 (instrument LH00688) | `255WHFLT4`, lane 1 (instrument LH01236) | |
| Q30 | | 92.1–93.7% | |
| GC | | 25.2–26.3% | |

Report: `20261215_HN00295877_WGB_Report/`. Links and md5sums:
`20261215_HN00295877_WGB_Report/assets/spgs/HN00295877_18samples_md5sum_DownloadLink.txt`.

**The download links expire two weeks after delivery, about 2026-12-29.**
Staging on gannet comes first and should start now.

This is the deeper sequencing that the results summary asked for. Run 1
gave 1.7–2.4× per CpG per library. Adding run 2 multiplies raw sequence by
about 3.2, so expect roughly **5–7× per CpG** after duplicates. Duplication
will be higher than run 1's 9–14%, because run 2 resamples the same
molecules.

## Assumption to confirm first

The plan assumes run 2 is **the same libraries put back on the sequencer**,
not new libraries from the same DNA. The identical names and kit suggest
that, but the report does not say so. It matters for duplicates:

- **Same libraries:** PCR duplicates span the two runs. Reads from both runs
  must be deduplicated **together**, per library.
- **New libraries from the same DNA:** deduplicate each run separately, then
  merge. Duplicates across runs would be coincidence, not PCR copies.

Confirm with Macrogen (or the collaborator who ordered it). Step 2 below
also checks it from the data: the cross-run duplicate rate is high for the
same library and near zero for a new one.

## Principles

- **Run 1 results stay as they are.** Tag the repository before any change
  (`git tag run1-final`). Combined results go to new directories, so the
  dashboard, results summary and data note can cite either.
- **One pipeline, both runs.** Same trimming (CLIP=15), MAXINS=1000 and
  extraction settings as run 1, unless M-bias on run 2 says otherwise.
- **Fix the analysis before looking.** The final model, contrasts, thresholds
  and number of permutations are written down (step 6) before any combined
  differential test runs. The depth check made a prediction, and this is the
  chance to test it honestly.
- **Same compute pattern.** Stage on gannet, stream one library at a time to
  Hyak, ckpt first, push outputs back to gannet, link from the dashboard.

## Steps

### 1. Stage run 2 on gannet (now, before 2026-12-29)

**Done 2026-12-18.** All 36 files in gannet `raw/HN00295877/`, every md5sum
matching Macrogen's list (13:36–16:29, about 18 MB/s).

- Run 2 file names are identical to run 1 (`G1_HK1_1.fastq.gz` and so on).
  They **must not** go into the existing `raw/`. Put them in
  `raw/HN00295877/`, with its own `md5-verified.txt`.
- Change `code/01-download-to-gannet.sh` to take the links file as an
  argument (or a `RUN` variable). Run it on gannet in tmux:
  `bash code/01-download-to-gannet.sh <gannet>/raw/HN00295877 <links file>`.
- About 185 GB. Check that gannet has room first.
- Done when all 36 files show OK against Macrogen's md5sums.

### 2. QC run 2 on its own

- FastQC and MultiQC on the run 2 FASTQs:
  `sbatch --export=ALL,SEQRUN=2 code/02-fastqc-raw.sh`, then the same for
  `code/02b-multiqc.sh`. Output to `output/qc/fastqc-raw-HN00295877/`,
  `output/qc/multiqc-raw-HN00295877/` and `output/qc/flowcell-lane-HN00295877.tsv`.
  `SEQRUN` in `code/00-config.sh` selects the run.

**Result, 2026-12-18** (FastQC array 44360303, 18 of 18 completed;
MultiQC job 44360304 queued behind it on ckpt):

- **One flowcell and lane** for all 18 libraries (`255WHFLT4`, lane 1), on a
  different instrument from run 1. Run is a clean batch, fully crossed with
  library.
- **Yield:** 76.3–98.8 M read pairs per library (`G1_HK4` lowest, as in
  run 1). GC 24–26%, as expected after conversion.
- **Quality:** R1 is better than run 1 at every position (mean Q40.6 against
  Q39.5 over bases 16–50). R2 from base 7 onward matches or beats run 1.
- **Adapters:** at most 2.5–4.7% at the 3' end, the same as run 1.
- **Base content:** identical to run 1 at every position of R1, and at
  every position of R2 from base 4 onward, including the adaptase tail
  (R2 bases 4–20) that CLIP=15 removes.
- **The one difference: R2 bases 1–3.** Run 2 reads mostly T there (70%)
  where run 1 read mostly G (80%), and quality is low (mean Q28.5, lower
  quartile Q16.5). Every per-tile quality failure in run 2 (1,424
  tile-position cells, in 10 of 18 R2 files) is at R2 bases 1–3; none
  elsewhere, none in R1. These look like early-cycle calling problems on
  this flowcell, not a library difference, since base 4 on is identical.
  **CLIP=15 removes these bases before alignment, so no settings change.**
- Consequence for later steps: keep CLIP=15 and the M-bias ignores
  (R1 3 bp, R2 9 bp); confirm on the pilot's M-bias as planned.
- Read the flowcell and lane from the read headers. Run 1 was one flowcell
  and one lane, so run is a clean batch variable.
- Check per-base content and adaptase tail. CLIP=15 and the M-bias ignore
  settings (R1 3 bp, R2 9 bp) were chosen on run 1. Confirm them on one run 2
  library before the full array.

### 3. Pilot on one library (`G1_HK1`)

Runs the step 4 pipeline on one library, deduplicating jointly and also
each run on its own:

```bash
sbatch --array=1 --export=ALL,RELEASE=v2,PER_RUN_DEDUP=1 code/04-trim-align-dedup.sh
RELEASE=v2 bash code/04b-pilot-summary.sh G1_HK1       # login node, when 04 is done
```

`04b-pilot-summary.sh` writes `qc/pilot/G1_HK1.summary.tsv` and
`G1_HK1.reading.txt` (on gannet under `output/v2/qc/pilot/`): pairs,
mapping, CpG and CHH methylation and duplicates for each run and combined,
the duplicates found only across runs, and CpG methylation by read position
for each run. Its reading of the cross-run duplicates (at least 1% of
alignments: same libraries; under 0.1%: separate libraries) sets
`DEDUP_MODE` for step 5. The per-run deduplicated BAMs go to gannet
`output/v2/dedup/` for the identity and agreement checks, which still need a
script.

It checks:

- mapping efficiency and conversion, against run 1;
- M-bias, against run 1;
- **duplicates across runs**: deduplicate run 1 + run 2 together and compare
  with each run alone. This settles the same-library question.
- **identity**: genotype concordance between run 1 and run 2 at the SNPs
  already called (`code/12-genotypes.sh`, `12b-call-variants.sh`). A
  library label swap at Macrogen would show here.
- per-CpG methylation agreement between runs at shared covered CpGs. The two
  runs are technical replicates of one library, so they should match closely.

### 4. Pipeline changes for two runs per library

In `code/00-config.sh` and `code/04-trim-align-dedup.sh`:

- A list of runs (raw directory and links file each). `fetch_raw` pulls a
  library's reads from every run and checks each file against its own run's
  md5sums.
- Trim **each run separately** (so the logs stay per run), then align all
  chunks of all runs, then **one `deduplicate_bismark --multiple` call over
  every chunk BAM of the library** (if step 3 confirms same libraries).
- Name the chunks by run (`G1_HK1.r1.chunk00`, `G1_HK1.r2.chunk00`), so the
  Bismark reports can be split by run later.
- A `RELEASE` variable (default `v2`) that moves work to
  `$WORK/v2/` on Hyak and `output/v2/` on gannet, so nothing from run 1 is
  overwritten.

**Written 2026-12-18; tested with fake tools, not yet on Hyak.**

- `code/00-config.sh`: `RELEASE=v2` puts work in `$WORK/v2` and results in
  gannet `output/v2/`; unset keeps the run 1 layout exactly. `set_run` points
  fetching and md5 checks at one run; `SEQRUNS` lists the runs to combine
  (`"1 2"` in v2). `OUTWEB` is where later steps read results from gannet
  (08, 10, 12, 14, 16, 17 now use it). Without `RELEASE=v2`, 04 and 05 refuse
  run 2, so run 1 results cannot be overwritten.
- `code/04-trim-align-dedup.sh`: trims, checks and splits each run, names
  files by order number (`G1_HK1.HN00295877_1.chunk03`), aligns every
  chunk, then deduplicates. `DEDUP_MODE=joint` (default) is one
  deduplication over all chunks of both runs; `per-run` deduplicates each
  run and concatenates. `PER_RUN_DEDUP=1` adds per-run BAMs, reports and
  M-bias tables to a joint run (the pilot). In the run 1 layout, file names
  are unchanged.
- `code/06-collect-metrics.sh`: with `RELEASE=v2` writes
  `docs/metrics-v2.js` and `output/v2/`, summing reports over both runs.
- Dry runs checked: both layouts, both deduplication modes, resuming, the
  guards, and the cross-run duplicate count against known fake data (same
  library: 1,664 of 9,000 found, exactly the true number; separate
  libraries: 0).

Simplest and cleanest is to realign run 1 from raw alongside run 2. Run 1's
chunk BAMs were deleted after deduplication, and it is only 30% of the
combined data. (A cheaper alternative is to deduplicate run 1's existing
deduplicated BAM together with run 2's chunk BAMs. It gives nearly the same
result, but provenance is messier. Use it only if compute is short.)

Resource check: each library is now about 3× the reads.

- **Alignment (04)** took 1.6–3.5 h per library for run 1 on ckpt, six at a
  time, never preempted. At about 3.3× the reads expect 7–9 h per library,
  so about one requeue each; a requeue repeats at most one 10 M-pair chunk
  (~35 min). ckpt is the faster place overall because it runs many libraries
  at once; the lab allocations fit one 04 task each.
- **Extraction (05)**, revised 2026-12-18 from run 1's output timestamps:
  run 1 took ~2 h 15 min per library, of which only ~30 min grows with depth
  (calls ~20 min, coverage ~10 min). Two ~50 min steps are genome-wide and
  fixed, and one of them, the extractor's own `--cytosine_report`, duplicated
  what `coverage2cytosine` writes next (identical size in every library) and
  was read by nothing. It is dropped, and 05 now has two resumable steps:
  calls plus coverage (~1.5 h at the combined depth), then `coverage2cytosine`
  (~50 min). Both fit ckpt's window, so **05 also runs on ckpt**. The
  earlier plan to run 05 only on lab allocations scaled the whole run 1 time
  by 3.3 and was wrong. The pilot's extraction checks these estimates.

**ckpt first for everything; lab allocations for libraries that keep being
preempted.** `bash code/00-requeues.sh 04-trim-align` lists each task's
requeue count. A task past two or three requeues is moved: cancel that
ckpt task, then resubmit the same array index on a lab allocation. The step
markers mean it continues where it stopped (README, "Moving a task off
ckpt"). Cancel first: a library run by two tasks at once collides.

Allocations that are not preempted, all usable for this run (confirmed
2026-12-18):

| Account / partition | CPUs | Memory | Fits at once |
|---|---|---|---|
| `srlab` / `cpu-g2-mem2x` | 32 | 503 GB | one 04 task (32 CPUs, 160 GB), or one 05 task |
| `coenv` / `compute` | 40 | 188 GB | one 04 task, or one 05 task (24 CPUs, 80 GB) |
| `coenv` / `cpu-g2` | 28 | | one 04 task with `PARALLEL=6`, or one 05 task |

### 5. Reprocess all 18 libraries

On ckpt, after the pilot (G1_HK1 is done by it):

```bash
j=$(sbatch --parsable --array=2-18%8 --export=ALL,RELEASE=v2 code/04-trim-align-dedup.sh)
sbatch --array=2-18%8 --dependency=aftercorr:$j --export=ALL,RELEASE=v2 code/05-extract.sh
```

`aftercorr` starts extraction of each library as soon as that library's
alignment succeeds, instead of waiting for all 17. `G1_HK1` is extracted
after the pilot with `--array=1`.

then `06-collect-metrics.sh` and `02b-multiqc.sh` with `RELEASE=v2`. With
eight at a time, expect about 20 h for 04 and about 6 h for 05.
New numbers for the dashboard: reads per run, duplication, mapping, conversion
and CpG depth per library (≥1, ≥5, ≥10 reads), combined and by run.

Done when every library has a combined deduplicated BAM, merged CpG coverage
and coverage table on gannet under `output/v2/`.

### 6. Write down the combined analysis before running it

In `plan/integrate-HN00295877.md` (this file), before any combined test:

- **Primary model:** `group + genetic_group + sex_sdY + global_meth`, without
  `G1_HK5`, polymorphic CpGs masked. This is the run 1 final model.
  `global_meth` is recomputed from the combined data.
- **Run as a factor:** not needed in the model if both runs come from the
  same library, because every library has both runs. Check that it is not
  needed by comparing run 1 and run 2 methylation per library (step 7).
- **Units:** 1 kb windows (as run 1, for direct comparison), genes,
  promoters, and **new at this depth**: single CpGs and DMRs (DSS
  `DMLtest`/`callDMR` with smoothing, or dmrseq), in CpGs with ≥5 reads in
  every library.
- **Contrasts:** G2 vs G1, G6 vs G1, G6 vs G2.
- **Null:** 100 label permutations within genetic-group strata (run 1 used
  20). Results reported as observed against the permutation distribution,
  not nominal FDR alone.
- **Prediction from the run 1 depth check:** an excess over chance against
  control (77 windows at run 1 depth, rising with depth), and **no** excess
  for G6 vs G2. Record the prediction here and report whether it held.
- **Pre-specified antiviral set:** the same 335 genes, unless the
  collaborators revise the list before the combined test runs.

### 7. Re-run the analyses on combined data

Each one writes to `output/v2/...` and keeps its run 1 counterpart.

| Order | Step | Script | What changes with depth |
|---|---|---|---|
| 1 | Run 1 vs run 2 agreement per library | new, small | technical replicate check; G1_HK5 should look the same in both runs if it is a sample property |
| 2 | Sample QC on windows | `08-sample-qc.sh` | more windows pass filters |
| 3 | Genotypes, relatedness, SNP mask | `12-genotypes.sh`, `12b-call-variants.sh`, `16-snp-mask.sh` | more SNPs, better per-fish calls; recheck the two genetic groups |
| 4 | Global methylation shift | `11-global-methylation.sh` | does the 0.61-point shift replicate; update `global_meth` in the sample sheet |
| 5 | Window, gene, promoter DSS + permutations | `09-dss.sh`, `09b-dss-permute.sh`, `10-features.sh` | the main test of the prediction |
| 6 | Single-CpG and DMR calls + permutations | new (`18-dmr.*`) | only possible at this depth |
| 7 | Target gene set | `13-target-genes.sh` | more power per gene |
| 8 | Variability between fish | `15-variability.sh` | |
| 9 | Reference methylome, low/unmethylated regions | `14-pool-methylome.sh`, `17-low-meth-regions.sh` | about 3× pooled depth; more CpGs at ≥10× |
| 10 | Depth curve extended | `09-dss.sh` with downsampling | thin combined data to run 1 depth and halves; check the curve |

### 8. Reports and dashboard

- Dashboard: a "Run 2" section with staging, QC and reprocessing progress
  first, then combined results beside run 1. Run 1 numbers stay visible.
- `README.md`: data section lists both orders and both raw directories.
- `data/samples.tsv`: add per-library read counts by run if useful; update
  `global_meth` (combined) as a new column, keep the run 1 value.
- `reports/results-summary.md`: a new version for the combined data, stating
  what replicated and what did not.
- `reports/methylome-data-note.md`: update to the combined reference
  methylome. That is the strongest product and gains the most from depth.

## Storage and compute

| | Estimate |
|---|---|
| gannet raw, new | ~185 GB |
| gannet BAMs, combined (dedup) | ~2.5× run 1's dedup BAMs |
| Hyak scrubbed per library in flight | ~15 GB raw + trimmed + chunk BAMs; 6 at a time |
| Alignment | ~3× run 1 per library |
| Extraction | ~3× run 1; likely too long for ckpt |

Scrubbed was 97% full across all users on 2026-12-18 (5.3 TB free). If it
is short for the full run, up to **5 TB of `/gscratch/coenv/sr320`** may be
used as temporary space (8.8 TB free on that volume that day). Point a job
at it with `WORK`, which `code/00-config.sh` honours (`v2/` is added under
it):

```bash
sbatch --export=ALL,RELEASE=v2,WORK=/gscratch/coenv/sr320/project-ssal-ipn code/04-trim-align-dedup.sh
```

Every step of one release must use the same `WORK`, since 05 and later read
04's files from there. That space is not scrubbed, so empty it once results
are on gannet.

## Open questions

1. Same libraries resequenced, or new libraries? (Macrogen, and step 3.)
2. Why the order went in: was it the full deeper run, or is more coming?
3. The collaborator questions in `reports/results-summary.md` still stand,
   especially sampling and extraction batches (for the global shift) and
   whether the two genetic groups are families.
