#!/usr/bin/env Rscript
# Differential methylation between treatment groups on fixed windows, with
# DSS's multi-factor beta-binomial model. Called by code/09-dss.sh:
#   Rscript code/09-dss.R samples.tsv tiles_dir out_dir tile_bp run_name
#
# Each window (summed methylated and total reads per library, from
# code/08-sample-qc.sh) is one locus. Windows, not single CpGs, because the
# libraries have about 2x per CpG. Settings come from the environment:
#   FORMULA    right-hand side of the model  (default "group + qc_cluster + sex_sdY").
#              Add global_meth (each library's overall CpG methylation, from
#              code/11-global-methylation.sh) to test for differences beyond a
#              genome-wide shift; global_meth_v2 is the same from both runs.
#   EXCLUDE    comma-separated libraries to leave out (default none)
#   MIN_READS  reads required in every library (default 10)
#   MIN_CPGS   covered CpGs required in every library (default 3)
#   FDR        significance threshold (default 0.05)
#   MIN_DIFF   methylation difference, in points, for the "large" count (default 10)
#   PERMUTE    seed for a null run: group labels are shuffled among libraries that
#              share the same covariate values (default 0 = real labels)
#   PERMUTE_VAR  which factor PERMUTE shuffles (default group); e.g. sex_sdY for
#              the chance rate of the sex test
#   PERMUTE_STRATA  factors within which labels are shuffled (default: all other
#              factors in the model; "none" shuffles freely)
#   SUMMARY_ONLY  1 = write only summary.tsv (used for permutations)
#   DOWNSAMPLE fraction of reads to keep (default 1). Counts are thinned at random
#              after the MIN_READS filter, so every depth tests the same loci.
#              DS_SEED (default 1) fixes the thinning, independent of PERMUTE.
#   GLOBAL_OFFSET  optional numeric sample-sheet column (e.g. global_meth_v2) for
#              a collinearity-free fixed global-shift adjustment. Each library's
#              methylated counts X are binomially thinned with probability
#              min(col) / col[i], keeping total reads N unchanged, so the global
#              shift is removed without adding a free per-locus slope to FORMULA.
#              OFFSET_SEED (default 1) fixes the thinning, independent of PERMUTE.
#   CALL_DMR   1 = also call regions with DSS callDMR on each group contrast
#              (P_DMR default 1e-5, MINLEN 50 bp, MINCG 3, DIS_MERGE 100 bp) and
#              count them in summary.tsv (column dmrs, also in permutations).
#              Meant for single-CpG tables (code/19-cpg-tables.sh, TILE=1).
#   FEATURES   feature table from code/10-features.sh. When set, the loci are
#              genes or promoters instead of windows: tiles_dir then holds
#              per-library counts keyed by feature index, results carry the
#              feature annotation, and no regions are merged.
#
# Writes to out_dir/run_name:
#   <contrast>.windows.tsv.gz   every tested window: group means, difference, stat, p, FDR
#   <contrast>.sig.tsv          windows with FDR below the threshold
#   <contrast>.regions.tsv      adjacent significant windows of one direction, merged
#   <contrast>.dmrs.tsv         with CALL_DMR=1: callDMR regions, with the mean
#                               group difference over their CpGs
#   design-diagnostics.tsv      VIFs and contrast SE multipliers / variance inflation
#   summary.tsv                 counts per contrast and per covariate
#   run.pdf                     p-value histograms and volcano plots
# The DSS statistic has no effect size, so the difference reported is that of
# pooled group methylation (sum of methylated reads / sum of reads).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) stop("usage: 09-dss.R samples.tsv tiles_dir out_dir tile_bp run_name")
samples_file <- args[1]; tiles_dir <- args[2]; tile_bp <- as.integer(args[4])
run <- args[5]; out_dir <- file.path(args[3], run)
rhs <- Sys.getenv("FORMULA", "group + qc_cluster + sex_sdY")
exclude <- strsplit(Sys.getenv("EXCLUDE", ""), ",")[[1]]
min_reads <- as.integer(Sys.getenv("MIN_READS", "10"))
min_cpgs <- as.integer(Sys.getenv("MIN_CPGS", "3"))
fdr_cut <- as.numeric(Sys.getenv("FDR", "0.05"))
min_diff <- as.numeric(Sys.getenv("MIN_DIFF", "10"))
permute <- as.integer(Sys.getenv("PERMUTE", "0"))
summary_only <- Sys.getenv("SUMMARY_ONLY", "0") == "1"
permute_var <- Sys.getenv("PERMUTE_VAR", "group")
features_file <- Sys.getenv("FEATURES", "")
downsample <- as.numeric(Sys.getenv("DOWNSAMPLE", "1"))
global_offset <- Sys.getenv("GLOBAL_OFFSET", "")
offset_seed <- as.integer(Sys.getenv("OFFSET_SEED", "1"))
call_dmr <- Sys.getenv("CALL_DMR", "0") == "1"
dmr_p <- as.numeric(Sys.getenv("P_DMR", "1e-5")); dmr_minlen <- as.numeric(Sys.getenv("MINLEN", "50"))
dmr_mincg <- as.numeric(Sys.getenv("MINCG", "3")); dmr_merge <- as.numeric(Sys.getenv("DIS_MERGE", "100"))
ds_seed <- as.integer(Sys.getenv("DS_SEED", "1"))
feat <- if (nzchar(features_file)) read.delim(features_file, quote = "", stringsAsFactors = FALSE) else NULL
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(lib)) { dir.create(lib, showWarnings = FALSE, recursive = TRUE); .libPaths(c(lib, .libPaths())) }
if (!requireNamespace("DSS", quietly = TRUE)) {
  message("DSS not found; installing into ", .libPaths()[1])
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", lib = .libPaths()[1], repos = "https://cloud.r-project.org")
  BiocManager::install("DSS", lib = .libPaths()[1], update = FALSE, ask = FALSE)
}
suppressPackageStartupMessages(library(DSS))
message("DSS ", packageVersion("DSS"), "; run '", run, "'; model ~ ", rhs,
        if (length(exclude)) paste0("; without ", paste(exclude, collapse = ", ")) else "")

# ---- samples and design -----------------------------------------------------
ss <- read.delim(samples_file, stringsAsFactors = FALSE)
ss <- ss[!ss$sample %in% exclude, ]
libs <- ss$sample
vars <- all.vars(as.formula(paste("~", rhs)))
miss <- setdiff(vars, names(ss)); if (length(miss)) stop("not in sample sheet: ", paste(miss, collapse = ", "))
# Numeric sample-sheet columns named in NUMERIC (default global_meth) stay
# numeric and are centred; everything else is a factor.
numeric_vars <- intersect(strsplit(Sys.getenv("NUMERIC", "global_meth,global_meth_v2,dup_v2"), ",")[[1]], vars)
design <- as.data.frame(lapply(vars, function(v) if (v %in% numeric_vars) ss[[v]] - mean(ss[[v]]) else factor(ss[[v]])))
names(design) <- vars; rownames(design) <- libs
if (!"group" %in% vars) stop("the model must contain 'group'")
if (nzchar(global_offset)) {
  if (!global_offset %in% names(ss)) stop("GLOBAL_OFFSET column not in sample sheet: ", global_offset)
  if (!is.numeric(ss[[global_offset]]) || any(!is.finite(ss[[global_offset]])) || any(ss[[global_offset]] <= 0))
    stop("GLOBAL_OFFSET column must be finite positive numbers: ", global_offset)
  if (global_offset %in% vars)
    stop("GLOBAL_OFFSET (", global_offset, ") must not also appear in FORMULA (choose fixed offset or free slope)")
}
groups <- levels(design$group)
kept_labels <- NA
if (permute > 0) {
  # Shuffle group labels within strata of the other model terms, so the
  # covariates keep their real values and their balance across groups.
  set.seed(permute)
  if (!permute_var %in% setdiff(vars, numeric_vars)) stop("PERMUTE_VAR must be a factor in the model")
  others <- setdiff(vars, c(permute_var, numeric_vars))   # strata from the other factors,
  ps <- Sys.getenv("PERMUTE_STRATA", "")                   # or only those named in PERMUTE_STRATA ("none" for no strata)
  if (nzchar(ps)) others <- intersect(others, strsplit(ps, ",")[[1]])
  strata <- if (length(others)) interaction(design[others], drop = TRUE) else factor(rep(1, nrow(design)))
  real <- design[[permute_var]]
  for (s in levels(strata)) { i <- which(strata == s); if (length(i) > 1) design[[permute_var]][i] <- real[i][sample(length(i))] }
  kept_labels <- sum(design[[permute_var]] == real)
  write.table(data.frame(sample = libs, variable = permute_var, real = real, permuted = design[[permute_var]]), file.path(out_dir, "labels.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  message("permutation ", permute, ": ", kept_labels, " of ", length(libs), " libraries keep their real label")
}
print(table(design[setdiff(vars, numeric_vars)]))

# ---- design-matrix collinearity diagnostics ---------------------------------
form <- as.formula(paste("~", rhs))
mm <- model.matrix(form, design)
cn_mm <- colnames(mm)
non_int <- setdiff(seq_len(ncol(mm)), which(cn_mm == "(Intercept)"))
XtX_inv <- tryCatch(solve(crossprod(mm)), error = function(e) NULL)
vif_rows <- lapply(non_int, function(k) {
  if (length(non_int) < 2) {
    r2_k <- 0
  } else {
    others <- mm[, setdiff(non_int, k), drop = FALSE]
    y_k <- mm[, k]
    fit_k <- lm.fit(cbind(1, others), y_k)
    ss_tot <- sum((y_k - mean(y_k))^2)
    r2_k <- if (ss_tot > 0) 1 - sum(fit_k$residuals^2) / ss_tot else 0
  }
  data.frame(type = "vif", term = cn_mm[k], r2 = round(r2_k, 4),
             vif = if (r2_k < 1) round(1 / (1 - r2_k), 3) else Inf,
             se_factor = NA_real_, se_factor_no_numeric = NA_real_, var_inflation = NA_real_,
             stringsAsFactors = FALSE)
})
fac_vars <- setdiff(vars, numeric_vars)
XtX_inv_fac <- if (length(numeric_vars) > 0 && !is.null(XtX_inv)) {
  mm_fac <- model.matrix(as.formula(paste("~", paste(fac_vars, collapse = " + "))), design)
  cn_fac <- colnames(mm_fac)
  tryCatch(solve(crossprod(mm_fac)), error = function(e) NULL)
} else {
  cn_fac <- cn_mm
  XtX_inv
}
contrast_pairs <- list()
for (g in groups[-1]) contrast_pairs[[paste0(g, "_vs_", groups[1])]] <- c(groups[1], g)
if (length(groups) > 2) for (i in 2:(length(groups) - 1)) for (j in (i + 1):length(groups))
  contrast_pairs[[paste0(groups[j], "_vs_", groups[i])]] <- c(groups[i], groups[j])
se_rows <- lapply(names(contrast_pairs), function(nm) {
  ab <- contrast_pairs[[nm]]; a <- ab[1]; b <- ab[2]
  make_c <- function(cn_vec) {
    cv <- rep(0, length(cn_vec))
    if (b != groups[1]) cv[cn_vec == paste0("group", b)] <- 1
    if (a != groups[1]) cv[cn_vec == paste0("group", a)] <- -1
    cv
  }
  se_full <- if (!is.null(XtX_inv)) { cv <- make_c(cn_mm); sqrt(drop(t(cv) %*% XtX_inv %*% cv)) } else NA_real_
  se_fac <- if (!is.null(XtX_inv_fac)) { cv <- make_c(cn_fac); sqrt(drop(t(cv) %*% XtX_inv_fac %*% cv)) } else NA_real_
  data.frame(type = "contrast_se", term = nm, r2 = NA_real_, vif = NA_real_,
             se_factor = round(se_full, 4), se_factor_no_numeric = round(se_fac, 4),
             var_inflation = if (is.finite(se_full) && is.finite(se_fac) && se_fac > 0) round((se_full / se_fac)^2, 3) else NA_real_,
             stringsAsFactors = FALSE)
})
design_diag <- do.call(rbind, c(vif_rows, se_rows))
if (permute == 0 || !summary_only) {
  message("Design-matrix collinearity diagnostics:")
  print(design_diag, row.names = FALSE)
}
if (!summary_only) {
  write.table(design_diag, file.path(out_dir, "design-diagnostics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}

# ---- windows ---------------------------------------------------------------
read_tiles <- function(s) {
  d <- read.delim(gzfile(file.path(tiles_dir, paste0(s, ".tsv.gz"))), header = FALSE,
                  col.names = c("chr", "start", "meth", "total", "cpgs"),
                  colClasses = c("character", "numeric", "numeric", "numeric", "numeric"))
  d <- d[d$total >= min_reads & d$cpgs >= min_cpgs, ]
  d$key <- paste(d$chr, format(d$start, scientific = FALSE, trim = TRUE), sep = ":")
  d
}
tl <- lapply(libs, read_tiles); names(tl) <- libs
keys <- Reduce(intersect, lapply(tl, `[[`, "key"))
message(length(keys), if (is.null(feat)) " windows" else " features", " with >= ", min_reads, " reads and >= ", min_cpgs, " CpGs in all ", length(libs), " libraries")
if (length(keys) < 100) stop("too few windows pass the filter")
ref <- tl[[1]][match(keys, tl[[1]]$key), c("chr", "start")]
o <- order(ref$chr, ref$start); keys <- keys[o]; ref <- ref[o, ]
X <- sapply(libs, function(s) tl[[s]]$meth[match(keys, tl[[s]]$key)])
N <- sapply(libs, function(s) tl[[s]]$total[match(keys, tl[[s]]$key)])
rm(tl); invisible(gc())

if (downsample < 1) {
  # Keep each read with probability `downsample`; the methylated reads kept
  # are a random draw from the reads kept (hypergeometric).
  set.seed(ds_seed)
  N2 <- matrix(rbinom(length(N), N, downsample), nrow(N), dimnames = dimnames(N))
  X2 <- matrix(rhyper(length(N), X, N - X, N2), nrow(N), dimnames = dimnames(N))
  ok <- rowSums(N2 == 0) == 0
  N <- N2[ok, , drop = FALSE]; X <- X2[ok, , drop = FALSE]; ref <- ref[ok, ]; keys <- keys[ok]
  rm(N2, X2)
  message("downsampled to ", downsample, ": ", nrow(N), " loci kept, median reads per library and locus ", median(N))
}

if (nzchar(global_offset)) {
  # Collinearity-free fixed global-shift adjustment: binomially thin each
  # library's methylated counts X[, j] by min(col) / col[j], leaving N intact.
  gvals <- ss[[global_offset]]
  scale_fac <- min(gvals) / gvals
  set.seed(offset_seed)
  for (j in seq_along(libs)) {
    if (scale_fac[j] < 1) X[, j] <- rbinom(nrow(X), X[, j], scale_fac[j])
  }
  adj_means <- round(100 * colSums(X) / colSums(N), 3)
  message("GLOBAL_OFFSET=", global_offset, " (seed ", offset_seed, "): scale factors ",
          round(min(scale_fac), 5), " to ", round(max(scale_fac), 5),
          "; adjusted pooled methylation across tested loci: ",
          min(adj_means), "% to ", max(adj_means), "%")
}

bs <- makeBSseqData(lapply(libs, function(s) data.frame(chr = ref$chr, pos = ref$start + 1, N = N[, s], X = X[, s])), libs)

# pooled methylation per group, in percent
gm <- sapply(groups, function(g) 100 * rowSums(X[, design$group == g, drop = FALSE]) / rowSums(N[, design$group == g, drop = FALSE]))

# ---- fit and test -----------------------------------------------------------
fit <- DMLfit.multiFactor(bs, design = design, formula = form)
cn <- colnames(fit$X); message("coefficients: ", paste(cn, collapse = ", "))

test_coef <- function(coef) DMLtest.multiFactor(fit, coef = coef)
test_pair <- function(a, b) {            # b minus a, both non-reference levels
  ca <- paste0("group", a); cb <- paste0("group", b)
  if ("Contrast" %in% names(formals(DMLtest.multiFactor))) {
    L <- matrix(0, length(cn), 1); L[cn == cb] <- 1; L[cn == ca] <- -1
    DMLtest.multiFactor(fit, Contrast = L)
  } else {                               # older DSS: refit with a as reference
    d2 <- design; d2$group <- relevel(d2$group, a)
    DMLtest.multiFactor(DMLfit.multiFactor(bs, design = d2, formula = form), coef = cb)
  }
}

merge_regions <- function(d) {           # adjacent significant windows, same direction
  if (!nrow(d)) return(data.frame())
  d <- d[order(d$chr, d$start), ]; dir <- sign(d$diff)
  new <- c(TRUE, d$chr[-1] != d$chr[-nrow(d)] | d$start[-1] != d$end[-nrow(d)] | dir[-1] != dir[-nrow(d)])
  id <- cumsum(new)
  data.frame(chr = d$chr[new], start = tapply(d$start, id, min), end = tapply(d$end, id, max),
             windows = as.vector(table(id)), mean_diff = round(tapply(d$diff, id, mean), 2),
             min_fdr = signif(tapply(d$fdr, id, min), 3), row.names = NULL)
}

summ <- list(); plots <- list()
one <- function(name, res, a = NULL, b = NULL) {
  i <- match(paste(res$chr, res$pos), paste(ref$chr, ref$start + 1))
  out <- if (is.null(feat)) data.frame(chr = res$chr, start = res$pos - 1, end = res$pos - 1 + tile_bp) else
    feat[match(res$pos - 1, feat$index), c("feature_id", "chr", "start", "end", "strand", "biotype", "description")]
  if (!is.null(a)) {
    out[[paste0("meth_", a)]] <- round(gm[i, a], 2); out[[paste0("meth_", b)]] <- round(gm[i, b], 2)
    out$diff <- round(gm[i, b] - gm[i, a], 2)
  }
  out$stat <- signif(res$stat, 4); out$pval <- signif(res$pvals, 4); out$fdr <- signif(res$fdrs, 4)
  out <- out[!is.na(out$pval), ]
  sig <- out[out$fdr < fdr_cut, ]
  p <- out$pval
  row <- data.frame(run = run, test = name, windows_tested = nrow(out), fdr_sig = nrow(sig),
                    p_below_0.001 = sum(p < 0.001), expected_p_below_0.001 = round(nrow(out) * 0.001),
                    lambda = round(median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1), 3))
  if (!is.null(a)) {
    if (!summary_only) {
    gz <- gzfile(file.path(out_dir, paste0(name, ".windows.tsv.gz")), "w")
    write.table(out, gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)
    write.table(sig[order(sig$fdr), ], file.path(out_dir, paste0(name, ".sig.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    if (is.null(feat)) write.table(merge_regions(sig), file.path(out_dir, paste0(name, ".regions.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    }
    row$sig_higher <- sum(sig$diff > 0); row$sig_lower <- sum(sig$diff < 0)
    row$sig_large <- sum(abs(sig$diff) >= min_diff)
    row$median_abs_diff_sig <- if (nrow(sig)) round(median(abs(sig$diff)), 2) else NA
    if (call_dmr) {
      dm <- suppressWarnings(callDMR(res, p.threshold = dmr_p, minlen = dmr_minlen, minCG = dmr_mincg, dis.merge = dmr_merge))
      if (is.null(dm)) dm <- data.frame()
      row$dmrs <- nrow(dm)
      if (nrow(dm)) {                     # mean group difference over each region's CpGs
        dm$chr <- as.character(dm$chr)
        md <- numeric(nrow(dm))
        for (k in seq_len(nrow(dm))) { j <- out$chr == dm$chr[k] & out$start >= dm$start[k] - 1 & out$start <= dm$end[k]
          md[k] <- mean(out$diff[j], na.rm = TRUE) }
        dm$mean_diff <- round(md, 2)
        row$dmrs_higher <- sum(md > 0, na.rm = TRUE); row$dmrs_lower <- sum(md < 0, na.rm = TRUE)
      } else { row$dmrs_higher <- 0; row$dmrs_lower <- 0 }
      if (!summary_only) write.table(dm, file.path(out_dir, paste0(name, ".dmrs.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    }
    plots[[name]] <<- out[, c("diff", "pval", "fdr")]
  } else {
    row$sig_higher <- NA; row$sig_lower <- NA; row$sig_large <- NA; row$median_abs_diff_sig <- NA
    if (call_dmr) { row$dmrs <- NA; row$dmrs_higher <- NA; row$dmrs_lower <- NA }
    if (!summary_only) write.table(sig[order(sig$fdr), ], file.path(out_dir, paste0(name, ".sig.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    plots[[name]] <<- out[, c("pval", "fdr")]
  }
  summ[[name]] <<- row
  message(name, ": ", nrow(sig), " of ", nrow(out), " windows at FDR < ", fdr_cut)
}

refg <- groups[1]
for (g in groups[-1]) one(paste0(g, "_vs_", refg), test_coef(paste0("group", g)), refg, g)
if (length(groups) > 2) for (i in 2:(length(groups) - 1)) for (j in (i + 1):length(groups))
  one(paste0(groups[j], "_vs_", groups[i]), test_pair(groups[i], groups[j]), groups[i], groups[j])
for (k in cn[!grepl("^group|Intercept", cn)]) one(paste0("covariate_", k), test_coef(k))   # how much the covariates matter

summ <- do.call(rbind, summ)
summ$permutation <- permute; summ$libraries_keeping_label <- kept_labels
summ$downsample <- downsample; summ$median_reads <- median(N)
write.table(summ, file.path(out_dir, "summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

if (!summary_only) {
pdf(file.path(out_dir, "run.pdf"), width = 9, height = 4.5)
for (nm in names(plots)) {
  d <- plots[[nm]]; par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
  hist(d$pval, breaks = 50, col = "grey70", border = "white", main = paste(nm, "p-values"), xlab = "p")
  if (!is.null(d$diff)) {
    k <- if (nrow(d) > 2e4) sample(nrow(d), 2e4) else seq_len(nrow(d)); k <- union(k, which(d$fdr < fdr_cut))   # subsample: keeps the PDF small
    plot(d$diff[k], -log10(d$pval[k]), pch = 16, cex = 0.3, col = ifelse(d$fdr[k] < fdr_cut, "#b84a4a", "#00000030"),
         xlab = "Difference in pooled methylation (points)", ylab = "-log10 p",
         main = paste0(sum(d$fdr < fdr_cut), " windows at FDR < ", fdr_cut))
  } else {
    e <- -log10(ppoints(nrow(d))); k <- unique(round(exp(seq(0, log(nrow(d)), length.out = 5000))))
    plot(e[k], -log10(sort(d$pval))[k], pch = 16, cex = 0.4, xlab = "Expected -log10 p", ylab = "Observed -log10 p", main = "QQ"); abline(0, 1, lty = 3)
  }
}
invisible(dev.off())
}
cat("\n"); print(summ, row.names = FALSE)
