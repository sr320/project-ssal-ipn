#!/usr/bin/env Rscript
# Summary of the run 1 vs run 2 agreement checks (code/18-run-agreement.sh).
#   Rscript code/18-run-agreement.R samples.tsv agree_dir out_dir
#
# Identity. At the run 1 SNPs, one read is drawn per site from each run of
# each library and, for every pair (run 1 of library i, run 2 of library j),
# the share of sites where the two drawn alleles differ is computed, as in
# code/12-relatedness.R. Two runs of the same fish differ only where the fish
# is heterozygous, so the diagonal should be clearly the lowest value in its
# row and column. Averaged over N_DRAW draws. Sites: minor allele drawn at
# least MIN_MINOR times and a read in at least MIN_OBS of the 36 run-libraries.
#
# Methylation. Per library: CpG methylation of each run over the five
# chromosomes, and per-CpG agreement between runs at CpGs with at least 5
# (and 10) reads in both. For context, the same per-CpG correlation between
# run 1 of each library and run 2 of every other library, on the first
# chromosome only: fish are similar, so this shows how much of the
# disagreement is sampling noise and how much is the fish.
#
# Writes: counts.tsv, methylation.tsv, identity.tsv, identity-matrix.tsv,
# meth-cross-matrix.tsv, reading.txt, identity.png, methylation.png.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: 18-run-agreement.R samples.tsv agree_dir out_dir")
ss <- read.delim(args[1], stringsAsFactors = FALSE); libs <- ss$sample; n <- length(libs)
agree <- args[2]; out <- args[3]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
min_minor <- as.integer(Sys.getenv("MIN_MINOR", "3")); min_obs <- as.integer(Sys.getenv("MIN_OBS", "20"))
n_draw <- as.integer(Sys.getenv("N_DRAW", "5"))
set.seed(1)
grp <- setNames(ss$group, libs)
wt <- function(x, f) write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- alignments per run ----------------------------------------------------
counts <- do.call(rbind, lapply(libs, function(s) read.delim(file.path(agree, s, "counts.tsv"), stringsAsFactors = FALSE)))
cw <- reshape(counts, idvar = "sample", timevar = "run", direction = "wide")
names(cw) <- sub("alignments\\.", "", names(cw))
cw$run2_share <- round(100 * cw$run2 / (cw$run1 + cw$run2), 1)
wt(cw, "counts.tsv")

# ---- methylation -----------------------------------------------------------
read_cov <- function(f) {
  d <- read.delim(gzfile(f), header = FALSE, colClasses = c("character", "integer", "NULL", "NULL", "integer", "integer"))
  names(d) <- c("chr", "pos", "m", "u"); d
}
chr1 <- NULL; cross <- list()
meth <- do.call(rbind, lapply(libs, function(s) {
  a <- read_cov(file.path(agree, s, "run1.cov.gz")); b <- read_cov(file.path(agree, s, "run2.cov.gz"))
  if (is.null(chr1)) chr1 <<- sort(unique(a$chr))[1]
  ka <- paste(a$chr, a$pos); kb <- paste(b$chr, b$pos); i <- match(ka, kb); h <- !is.na(i)
  ta <- a$m + a$u; tb <- b$m + b$u
  fa <- a$m / ta; fb <- b$m / tb
  st <- function(k) { w <- h & ta >= k; w[w] <- tb[i[w]] >= k
    x <- fa[w]; y <- fb[i[w]]
    c(n = sum(w), r = if (sum(w) > 2) cor(x, y) else NA, mad = 100 * mean(abs(x - y)), diff = 100 * mean(y - x)) }
  s5 <- st(5); s10 <- st(10)
  # first chromosome, kept for the cross-library comparison
  ca <- a$chr == chr1; cb <- b$chr == chr1
  cross[[s]] <<- list(k1 = a$pos[ca], m1 = a$m[ca], t1 = ta[ca], k2 = b$pos[cb], m2 = b$m[cb], t2 = tb[cb])
  message(s, ": ", s5["n"], " CpGs with 5+ reads in both runs, r = ", round(s5["r"], 3))
  data.frame(sample = s, group = grp[[s]],
             cpg_meth_run1 = round(100 * sum(a$m) / sum(ta), 2), cpg_meth_run2 = round(100 * sum(b$m) / sum(tb), 2),
             depth_run1 = round(mean(ta), 2), depth_run2 = round(mean(tb), 2),
             n_cpg_5 = s5[["n"]], r_5 = round(s5[["r"]], 4), mean_abs_diff_5 = round(s5[["mad"]], 2), mean_diff_5 = round(s5[["diff"]], 3),
             n_cpg_10 = s10[["n"]], r_10 = round(s10[["r"]], 4), mean_abs_diff_10 = round(s10[["mad"]], 2))
}))
meth$run_diff <- round(meth$cpg_meth_run2 - meth$cpg_meth_run1, 2)

# run 1 of library i against run 2 of library j, first chromosome, 5+ reads in both
R <- matrix(NA_real_, n, n, dimnames = list(paste0(libs, ".run1"), paste0(libs, ".run2")))
for (i in seq_len(n)) for (j in seq_len(n)) {
  p <- cross[[libs[i]]]; q <- cross[[libs[j]]]
  w <- which(p$t1 >= 5); k <- match(p$k1[w], q$k2); ok <- !is.na(k); w <- w[ok]; k <- k[ok]
  ok <- q$t2[k] >= 5; w <- w[ok]; k <- k[ok]
  if (length(w) > 2) R[i, j] <- cor(p$m1[w] / p$t1[w], q$m2[k] / q$t2[k])
}
meth$r_5_chr1_same <- round(diag(R), 4)
meth$r_5_chr1_other_median <- round(sapply(seq_len(n), function(i) median(c(R[i, -i], R[-i, i]))), 4)
meth$r_5_chr1_other_max <- round(sapply(seq_len(n), function(i) max(c(R[i, -i], R[-i, i]))), 4)
wt(meth, "methylation.tsv")
wt(data.frame(run1 = rownames(R), round(R, 4), check.names = FALSE), "meth-cross-matrix.tsv")

# ---- identity --------------------------------------------------------------
tabs <- lapply(libs, function(s) {
  do.call(rbind, lapply(c("CT", "GA"), function(st) {
    d <- read.delim(gzfile(file.path(agree, s, paste0("geno.", st, ".tsv.gz"))), header = FALSE,
                    colClasses = "character", col.names = c("chr", "pos", "ref", "alt", "r1", "r2"))
    d$key <- paste(st, d$chr, d$pos); d
  }))
})
keys <- unique(unlist(lapply(tabs, `[[`, "key")))
cnt <- function(x, part) { v <- suppressWarnings(as.numeric(if (part == 1) sub(",.*", "", x) else sub(".*,", "", x))); v[is.na(v)] <- 0; v }
REF <- ALT <- array(0, c(length(keys), n, 2))
for (i in seq_len(n)) {
  d <- tabs[[i]]; k <- match(d$key, keys)
  for (r in 1:2) { col <- d[[paste0("r", r)]]; REF[k, i, r] <- cnt(col, 1); ALT[k, i, r] <- cnt(col, 2) }
}
rm(tabs)
TOT <- REF + ALT
D <- matrix(0, n, n, dimnames = list(paste0(libs, ".run1"), paste0(libs, ".run2"))); B <- D; used <- 0
for (dr in seq_len(n_draw)) {
  A <- array(NA_integer_, dim(TOT)); h <- TOT > 0
  A[h] <- rbinom(sum(h), 1, (ALT / TOT)[h])
  obs <- rowSums(!is.na(A), dims = 1); nalt <- rowSums(A == 1, na.rm = TRUE, dims = 1)
  keep <- obs >= min_obs & pmin(nalt, obs - nalt) >= min_minor
  used <- used + sum(keep) / n_draw
  a1 <- A[keep, , 1]; a2 <- A[keep, , 2]
  o1 <- !is.na(a1); o2 <- !is.na(a2); z1 <- a1; z1[!o1] <- 0; z2 <- a2; z2[!o2] <- 0
  both <- crossprod(o1 * 1, o2 * 1)
  same <- crossprod(z1, z2) + crossprod((1 - z1) * o1, (1 - z2) * o2)
  D <- D + (both - same) / both; B <- B + both / n_draw
}
D <- D / n_draw
wt(data.frame(run1 = rownames(D), round(D, 5), check.names = FALSE), "identity-matrix.tsv")
id <- do.call(rbind, lapply(seq_len(n), function(i) {
  row <- D[i, ]; col <- D[, i]; ro <- row[-i]; co <- col[-i]
  near <- c(names(ro)[which.min(ro)], names(co)[which.min(co)])
  data.frame(sample = libs[i], self_distance = round(D[i, i], 4), shared_sites = round(B[i, i]),
             nearest_other_run2 = sub("\\.run2$", "", near[1]), nearest_other_run2_distance = round(min(ro), 4),
             nearest_other_run1 = sub("\\.run1$", "", near[2]), nearest_other_run1_distance = round(min(co), 4),
             median_other_distance = round(median(c(ro, co)), 4),
             match = D[i, i] < min(ro) && D[i, i] < min(co))
}))
wt(id, "identity.tsv")

# ---- plots -----------------------------------------------------------------
try({
  png(file.path(out, "identity.png"), width = 1600, height = 1400, res = 200)
  par(mar = c(7, 7, 3, 2))
  image(1:n, 1:n, t(D[n:1, ]), col = hcl.colors(50, "viridis", rev = TRUE), axes = FALSE,
        xlab = "", ylab = "", main = "Allele mismatch, run 1 (rows) vs run 2 (columns)")
  axis(1, 1:n, libs, las = 2, cex.axis = 0.7); axis(2, 1:n, rev(libs), las = 2, cex.axis = 0.7)
  dev.off()
  png(file.path(out, "methylation.png"), width = 1600, height = 1400, res = 200)
  lim <- range(c(meth$cpg_meth_run1, meth$cpg_meth_run2))
  plot(meth$cpg_meth_run1, meth$cpg_meth_run2, xlim = lim, ylim = lim, pch = 19,
       col = c(G1 = "#1b9e77", G2 = "#d95f02", G6 = "#7570b3")[meth$group],
       xlab = "CpG methylation, run 1 (%)", ylab = "CpG methylation, run 2 (%)",
       main = "CpG methylation per library, five chromosomes")
  abline(0, 1, lty = 2); text(meth$cpg_meth_run1, meth$cpg_meth_run2, meth$sample, pos = 4, cex = 0.6)
  dev.off()
})

# ---- reading ---------------------------------------------------------------
f <- function(x, d = 1) formatC(x, format = "f", digits = d)
lo <- meth[order(meth$cpg_meth_run1), ]
lines <- c(
  "Run 1 vs run 2 agreement (code/18-run-agreement.sh), on the five genotyping chromosomes.",
  "",
  "IDENTITY",
  sprintf("%d of %d libraries: run 2 matches run 1 of the same library better than any other library (and the reverse).",
          sum(id$match), n),
  sprintf("Allele mismatch, same library: %s-%s; nearest other library: %s-%s; median other: %s. About %d SNP sites used.",
          f(min(id$self_distance), 3), f(max(id$self_distance), 3),
          f(min(pmin(id$nearest_other_run2_distance, id$nearest_other_run1_distance)), 3),
          f(max(pmin(id$nearest_other_run2_distance, id$nearest_other_run1_distance)), 3),
          f(median(id$median_other_distance), 3), round(used)),
  if (any(!id$match)) paste("NOT matching:", paste(id$sample[!id$match], collapse = ", ")) else "No label swaps.",
  "",
  "METHYLATION",
  sprintf("Run 1 alignments are %s-%s%% of each library on these chromosomes.", f(min(100 - cw$run2_share)), f(max(100 - cw$run2_share))),
  sprintf("CpG methylation, run 2 minus run 1: %s to %s points (mean %s).", f(min(meth$run_diff), 2), f(max(meth$run_diff), 2), f(mean(meth$run_diff), 2)),
  sprintf("Lowest library in run 1: %s (%s%%); in run 2: %s (%s%%).", lo$sample[1], f(lo$cpg_meth_run1[1], 2),
          meth$sample[which.min(meth$cpg_meth_run2)], f(min(meth$cpg_meth_run2), 2)),
  sprintf("Per-CpG correlation between runs, CpGs with 5+ reads in both: %s-%s (%s-%s CpGs per library); mean absolute difference %s-%s points.",
          f(min(meth$r_5), 3), f(max(meth$r_5), 3), min(meth$n_cpg_5), max(meth$n_cpg_5), f(min(meth$mean_abs_diff_5)), f(max(meth$mean_abs_diff_5))),
  sprintf("With 10+ reads in both: r = %s-%s.", f(min(meth$r_10, na.rm = TRUE), 3), f(max(meth$r_10, na.rm = TRUE), 3)),
  sprintf("On %s, same library r = %s-%s against other libraries median %s (max %s).", chr1,
          f(min(meth$r_5_chr1_same), 3), f(max(meth$r_5_chr1_same), 3), f(median(meth$r_5_chr1_other_median), 3), f(max(meth$r_5_chr1_other_max), 3))
)
writeLines(lines, file.path(out, "reading.txt"))
message(paste(lines, collapse = "\n"))
