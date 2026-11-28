#!/usr/bin/env Rscript
# Is overall CpG methylation different between infected and control fish?
# Item A of plan/additional-analyses.md. Called by code/11-global-methylation.sh:
#   Rscript code/11-global-methylation.R samples.tsv tiles_dir features_dir metrics.js out_dir
#
# Per library, read-weighted methylation in several contexts (all windows,
# windows by methylation class, genes, promoters, each chromosome), then for
# each context: group means, infected minus control, a t-test, a label
# permutation p-value, and a linear model with conversion (non-CpG
# methylation), mean CpG depth, sex and QC cluster as covariates. Everything
# is done with all libraries and again without EXCLUDE (default G1_HK5).
# Base R only.
#
# Writes to out_dir: per-library.tsv, tests.tsv, chromosome-differences.tsv,
# window-shift.tsv, global-methylation.pdf (and PNGs when the build allows).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) stop("usage: 11-global-methylation.R samples.tsv tiles_dir features_dir metrics.js out_dir")
samples_file <- args[1]; tiles_dir <- args[2]; feat_dir <- args[3]; metrics_file <- args[4]; out_dir <- args[5]
outlier <- strsplit(Sys.getenv("EXCLUDE", "G1_HK5"), ",")[[1]]
control <- Sys.getenv("CONTROL", "G1")
n_perm <- as.integer(Sys.getenv("N_PERM", "20000"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(1)

ss <- read.delim(samples_file, stringsAsFactors = FALSE)
libs <- ss$sample
ss$infected <- ss$group != control

# conversion and depth per library, from the dashboard metrics file
mj <- readLines(metrics_file)
num <- function(s, key) { l <- grep(paste0('"', s, '"'), mj, value = TRUE)[1]
  if (is.na(l) || !grepl(paste0(key, ": "), l)) return(NA_real_)
  as.numeric(sub(paste0(".*\\b", key, ": ([0-9.]+).*"), "\\1", l)) }
ss$nonCpG <- sapply(libs, num, key = "chh")
ss$depth <- sapply(libs, num, key = "cpgDepth")

# ---- counts -----------------------------------------------------------------
read_counts <- function(dir, s) read.delim(gzfile(file.path(dir, paste0(s, ".tsv.gz"))), header = FALSE,
  col.names = c("chr", "start", "meth", "total", "cpgs"),
  colClasses = c("character", "numeric", "numeric", "numeric", "numeric"))
tl <- lapply(libs, function(s) { d <- read_counts(tiles_dir, s); d$key <- paste(d$chr, format(d$start, scientific = FALSE, trim = TRUE), sep = ":"); d })
names(tl) <- libs
keys <- unique(unlist(lapply(tl, `[[`, "key"), use.names = FALSE))
M <- matrix(0, length(keys), length(libs), dimnames = list(NULL, libs)); Tt <- M
for (s in libs) { i <- match(tl[[s]]$key, keys); M[i, s] <- tl[[s]]$meth; Tt[i, s] <- tl[[s]]$total }
chr <- sub(":[0-9]+$", "", keys); rm(tl); invisible(gc())
message(length(keys), " windows")

pooled <- rowSums(M) / rowSums(Tt)                     # class from all libraries pooled
cls <- cut(pooled, c(-Inf, 0.2, 0.8, Inf), labels = c("low (<20%)", "intermediate (20-80%)", "high (>80%)"), right = FALSE)
pct <- function(rows) 100 * colSums(M[rows, , drop = FALSE]) / colSums(Tt[rows, , drop = FALSE])

ctx <- list("all windows" = pct(TRUE))
for (k in levels(cls)) ctx[[paste("windows", k)]] <- pct(which(cls == k))
shared <- rowSums(Tt >= 10) == length(libs)            # unweighted: each window counts once
ctx[["shared windows, unweighted mean"]] <- 100 * colMeans(M[shared, ] / Tt[shared, ])
for (u in c("gene", "promoter")) if (dir.exists(file.path(feat_dir, u)))
  ctx[[paste0(u, "s")]] <- sapply(libs, function(s) { d <- read_counts(file.path(feat_dir, u), s); 100 * sum(d$meth) / sum(d$total) })

ctx <- ctx[!sapply(ctx, function(y) any(!is.finite(y)))]   # drop contexts with no reads in some library
per <- data.frame(ss[c("sample", "group", "infected", "sex_sdY", "qc_cluster", "nonCpG", "depth")],
                  round(as.data.frame(ctx, check.names = FALSE), 3), check.names = FALSE)
write.table(per, file.path(out_dir, "per-library.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- tests ------------------------------------------------------------------
perm_p <- function(y, g) {                              # two-sided, difference in means
  obs <- mean(y[g]) - mean(y[!g]); k <- sum(g)
  d <- replicate(n_perm, { i <- sample(length(y), k); mean(y[i]) - mean(y[-i]) })
  (1 + sum(abs(d) >= abs(obs))) / (n_perm + 1)
}
one_test <- function(name, y, d, label) {
  g <- d$infected
  fit <- summary(lm(y ~ infected + nonCpG + depth + sex_sdY + qc_cluster, data = cbind(d, y = y)))$coefficients
  gm <- tapply(y, d$group, mean)
  inf <- d$group != control; g2 <- unique(d$group[inf])
  data.frame(context = name, libraries = label, n = length(y),
             t(setNames(round(gm, 3), paste0("mean_", names(gm)))),
             infected_minus_control = round(mean(y[g]) - mean(y[!g]), 3),
             sd_within_groups = round(sqrt(mean(tapply(y, d$group, var))), 3),
             t_test_p = signif(t.test(y[g], y[!g])$p.value, 3),
             permutation_p = signif(perm_p(y, g), 3),
             adjusted_difference = round(fit["infectedTRUE", "Estimate"], 3),
             adjusted_p = signif(fit["infectedTRUE", "Pr(>|t|)"], 3),
             nonCpG_slope = round(fit["nonCpG", "Estimate"], 3), nonCpG_p = signif(fit["nonCpG", "Pr(>|t|)"], 3),
             between_infected_groups_p = if (length(g2) == 2) signif(t.test(y[d$group == g2[1]], y[d$group == g2[2]])$p.value, 3) else NA,
             check.names = FALSE)
}
keep <- !libs %in% outlier
tests <- do.call(rbind, lapply(names(ctx), function(nm) rbind(
  one_test(nm, ctx[[nm]], ss, "all"),
  one_test(nm, ctx[[nm]][keep], ss[keep, ], paste("without", paste(outlier, collapse = ","))))))
write.table(tests, file.path(out_dir, "tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- is the shift uniform? ----------------------------------------------------
is_chr <- grepl("^NC_", chr)
cm <- 100 * rowsum(M[is_chr, ], chr[is_chr]) / rowsum(Tt[is_chr, ], chr[is_chr])
g <- ss$infected[keep]
chr_diff <- data.frame(chromosome = rownames(cm),
  infected_minus_control = round(rowMeans(cm[, keep][, g]) - rowMeans(cm[, keep][, !g]), 3),
  t_test_p = signif(apply(cm[, keep], 1, function(y) t.test(y[g], y[!g])$p.value), 3))
write.table(chr_diff, file.path(out_dir, "chromosome-differences.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# per window: pooled infected minus pooled control (without the outlier), by class
kl <- libs[keep]; inf <- kl[ss$infected[keep]]; con <- kl[!ss$infected[keep]]
ok <- rowSums(Tt[, inf, drop = FALSE]) >= 30 & rowSums(Tt[, con, drop = FALSE]) >= 30
wd <- 100 * (rowSums(M[ok, inf]) / rowSums(Tt[ok, inf]) - rowSums(M[ok, con]) / rowSums(Tt[ok, con]))
wshift <- do.call(rbind, lapply(c("all", levels(cls)), function(k) { x <- if (k == "all") wd else wd[cls[ok] == k]
  data.frame(class = k, windows = length(x), mean_difference = round(mean(x), 3), median_difference = round(median(x), 3),
             pct_windows_higher_in_infected = round(100 * mean(x > 0), 2)) }))
write.table(wshift, file.path(out_dir, "window-shift.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- plots ------------------------------------------------------------------
gl <- unique(ss$group); gcol <- setNames(c("#3b6fb6", "#d1803a", "#4a9d6f", "#8a5aa8")[seq_along(gl)], gl)
strip <- function(nm) function() {
  par(mar = c(4, 4.5, 3, 1)); y <- ctx[[nm]]; x <- match(ss$group, gl) + ifelse(ss$sex_sdY == "M", 0.12, -0.12)
  plot(x, y, xaxt = "n", xlim = c(0.5, length(gl) + 0.5), pch = ifelse(ss$qc_cluster == "A", 19, 17), col = gcol[ss$group], cex = 1.5,
       xlab = "", ylab = "CpG methylation (%)", main = nm)
  axis(1, seq_along(gl), gl); for (i in seq_along(gl)) segments(i - 0.3, mean(y[ss$group == gl[i] & keep]), i + 0.3, lwd = 2)
  o <- which(!keep); if (length(o)) text(x[o], y[o], libs[o], pos = 4, cex = 0.7)
  r <- tests[tests$context == nm & tests$libraries != "all", ]
  mtext(sprintf("infected - control %.2f, permutation p %.3g, adjusted p %.3g (without %s); bars: group means without it",
                r$infected_minus_control, r$permutation_p, r$adjusted_p, paste(outlier, collapse = ",")), cex = 0.7)
  legend("bottomright", c("cluster A", "cluster B", "left: female, right: male"), pch = c(19, 17, NA), bty = "n", cex = 0.7)
}
plots <- setNames(lapply(names(ctx), strip), gsub("[^a-z0-9]+", "-", tolower(names(ctx))))
plots[["against-conversion"]] <- function() {
  par(mar = c(4.5, 4.5, 3, 1))
  plot(ss$nonCpG, ctx[["all windows"]], col = gcol[ss$group], pch = 19, cex = 1.5, xlab = "Non-CpG methylation (%), unconverted",
       ylab = "CpG methylation, all windows (%)", main = "Overall methylation against conversion")
  text(ss$nonCpG, ctx[["all windows"]], libs, pos = 3, cex = 0.6, xpd = NA); legend("topleft", names(gcol), col = gcol, pch = 19, bty = "n")
}
plots[["by-chromosome"]] <- function() {
  par(mar = c(7, 4.5, 3, 1))
  barplot(chr_diff$infected_minus_control, names.arg = chr_diff$chromosome, las = 2, cex.names = 0.6, col = "grey60", border = NA,
          ylab = "Infected - control (points)", main = paste("Difference per chromosome, without", paste(outlier, collapse = ",")))
}
pdf(file.path(out_dir, "global-methylation.pdf"), width = 8, height = 6); for (f in plots) f(); invisible(dev.off())
for (nm in names(plots)) {
  opened <- tryCatch({ png(file.path(out_dir, paste0(nm, ".png")), width = 1200, height = 900, res = 150,
                           type = if (isTRUE(capabilities("cairo"))) "cairo" else getOption("bitmapType")); TRUE },
                     warning = function(w) FALSE, error = function(e) FALSE)
  if (!opened) { graphics.off(); unlink(file.path(out_dir, paste0(nm, ".png"))); break }
  plots[[nm]](); invisible(dev.off())
}
options(width = 250); print(tests, row.names = FALSE); cat("\n"); print(wshift, row.names = FALSE)
cat("\nchromosomes: difference range", range(chr_diff$infected_minus_control), "; higher in infected on", sum(chr_diff$infected_minus_control > 0), "of", nrow(chr_diff), "\n")
