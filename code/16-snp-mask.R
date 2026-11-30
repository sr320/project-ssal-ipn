#!/usr/bin/env Rscript
# Summary of the polymorphic-CpG mask (item B step 4). Called by
# code/16-snp-mask.sh:
#   Rscript code/16-snp-mask.R mask_dir dss_dir tile_bp
#
# Reads mask_dir/dropped/<sample>.stats and .tsv.gz (CpGs left out of the
# masked windows) and, if present, the window tables of earlier unmasked DSS
# runs (dss_dir/<run>/<contrast>.windows.tsv.gz; permutation runs have none).
# Writes to mask_dir:
#   mask-libraries.tsv      per library: CpGs and reads masked, and methylation
#                           of masked CpGs against all CpGs (masked CpGs with a
#                           C>T allele should read lower)
#   polymorphic-cpgs.tsv.gz CpGs masked in any library: chr, C position,
#                           libraries with reads, pooled methylation (percent)
#   masked-windows.tsv.gz   windows holding masked CpGs: chr, start, masked CpGs
#   mask-vs-dss.tsv         per earlier run and contrast: share of tested windows
#                           and of FDR-significant windows that hold a masked
#                           CpG, with Fisher's exact test

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: 16-snp-mask.R mask_dir dss_dir tile_bp")
mask_dir <- args[1]; dss_dir <- args[2]; tile_bp <- as.integer(args[3])
fdr_cut <- as.numeric(Sys.getenv("FDR", "0.05"))
wt <- function(d, f) write.table(d, f, sep = "\t", quote = FALSE, row.names = FALSE)
wgz <- function(d, f) { g <- gzfile(f, "w"); write.table(d, g, sep = "\t", quote = FALSE, row.names = FALSE); close(g) }

# ---- per library ----------------------------------------------------------
st <- do.call(rbind, lapply(list.files(file.path(mask_dir, "dropped"), "\\.stats$", full.names = TRUE), read.delim))
st$pct_cpgs_masked <- round(100 * st$cpgs_masked / st$cpgs, 3)
st$pct_reads_masked <- round(100 * st$reads_masked / st$reads, 3)
st$meth_all <- round(100 * st$meth_reads / st$reads, 2)
st$meth_masked <- round(100 * st$meth_reads_masked / pmax(st$reads_masked, 1), 2)
wt(st, file.path(mask_dir, "mask-libraries.tsv"))
print(st[, c("sample", "cpgs_masked", "pct_cpgs_masked", "pct_reads_masked", "meth_all", "meth_masked")], row.names = FALSE)

# ---- polymorphic CpGs and their windows -------------------------------------
dr <- do.call(rbind, lapply(list.files(file.path(mask_dir, "dropped"), "\\.tsv\\.gz$", full.names = TRUE), function(f) {
  if (file.size(f) < 30) return(NULL)                      # empty gzip
  read.delim(gzfile(f), header = FALSE, col.names = c("chr", "pos", "meth", "unmeth"),
             colClasses = c("character", "numeric", "numeric", "numeric"))
}))
if (is.null(dr)) stop("no CpG was masked in any library; check the SNP list and the coverage files")
f <- factor(paste(dr$chr, format(dr$pos, scientific = FALSE, trim = TRUE)))
i <- match(levels(f), f)                                     # rowsum and tabulate follow levels(f)
pc <- data.frame(chr = dr$chr[i], pos = dr$pos[i], libraries = tabulate(f),
                 meth = round(100 * rowsum(dr$meth, f)[, 1] / pmax(rowsum(dr$meth + dr$unmeth, f)[, 1], 1), 1), row.names = NULL)
pc <- pc[order(pc$chr, pc$pos), ]
wgz(pc, file.path(mask_dir, "polymorphic-cpgs.tsv.gz"))
pc$start <- floor((pc$pos - 1) / tile_bp) * tile_bp
mw <- aggregate(list(masked_cpgs = pc$pos), pc[c("chr", "start")], length)
mw <- mw[order(mw$chr, mw$start), ]
wgz(mw, file.path(mask_dir, "masked-windows.tsv.gz"))
message(nrow(pc), " polymorphic CpGs with reads, in ", nrow(mw), " windows")

# ---- earlier unmasked runs ----------------------------------------------------
wkey <- paste(mw$chr, mw$start)
runs <- list.dirs(dss_dir, recursive = FALSE)
runs <- runs[!grepl("^(perm-|snpmask)|^(gene|promoter)-", basename(runs))]   # windows only, unmasked, real labels
res <- list()
for (r in runs) for (f in list.files(r, "_vs_.*\\.windows\\.tsv\\.gz$", full.names = TRUE)) {
  d <- read.delim(gzfile(f), colClasses = c(chr = "character"))
  if (!all(c("chr", "start", "fdr", "diff") %in% names(d)) || "feature_id" %in% names(d)) next
  hit <- paste(d$chr, d$start) %in% wkey; sig <- d$fdr < fdr_cut
  ft <- fisher.test(table(factor(hit, c(FALSE, TRUE)), factor(sig, c(FALSE, TRUE))))
  res[[f]] <- data.frame(run = basename(r), contrast = sub("\\.windows\\.tsv\\.gz$", "", basename(f)),
                         windows = length(hit), with_masked = sum(hit), pct_with_masked = round(100 * mean(hit), 2),
                         sig = sum(sig), sig_with_masked = sum(hit & sig),
                         pct_sig_with_masked = if (any(sig)) round(100 * mean(hit[sig]), 2) else NA,
                         odds_ratio = signif(unname(ft$estimate), 3), p = signif(ft$p.value, 3))
}
if (length(res)) {
  res <- do.call(rbind, res); rownames(res) <- NULL
  wt(res, file.path(mask_dir, "mask-vs-dss.tsv")); cat("\n"); print(res, row.names = FALSE)
} else message("no unmasked window tables in ", dss_dir, "; mask-vs-dss.tsv not written")
