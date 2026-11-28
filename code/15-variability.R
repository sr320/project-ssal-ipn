#!/usr/bin/env Rscript
# Does infection change how variable methylation is between fish?
# Item E of plan/additional-analyses.md. Called by code/15-variability.sh:
#   Rscript code/15-variability.R samples.tsv tiles_dir out_dir
#
# Per window and treatment group, the spread of methylation between fish is
# measured around the mean of each genetic group within the treatment group
# (so the known genetic split does not count as variability), and the part
# expected from read sampling alone, p(1-p)/reads, is subtracted. What is
# left is the excess, between-fish variance. Groups are compared on the same
# windows, and group labels are shuffled within genetic group for the chance
# distribution. Libraries in EXCLUDE (default G1_HK5) are left out. Base R.
#
# The absolute excess is overstated: at low depth each fish has reads on a
# different subset of the CpGs in a window, which adds spread that is neither
# biological nor covered by p(1-p)/reads. It affects all groups alike, so
# compare groups; do not read the absolute value as biological variance.
#
# Writes: variability-by-group.tsv, variability-test.tsv,
# most-variable-windows.tsv, variability.pdf (+ PNG).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: 15-variability.R samples.tsv tiles_dir out_dir")
ss <- read.delim(args[1], stringsAsFactors = FALSE); tiles_dir <- args[2]; out_dir <- args[3]
ss <- ss[!ss$sample %in% strsplit(Sys.getenv("EXCLUDE", "G1_HK5"), ",")[[1]], ]
libs <- ss$sample; control <- Sys.getenv("CONTROL", "G1")
min_reads <- as.integer(Sys.getenv("MIN_READS", "20")); n_perm <- as.integer(Sys.getenv("N_PERM", "500"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE); set.seed(1)

tl <- lapply(libs, function(s) { d <- read.delim(gzfile(file.path(tiles_dir, paste0(s, ".tsv.gz"))), header = FALSE,
  col.names = c("chr", "start", "meth", "total", "cpgs"), colClasses = c("character", "numeric", "numeric", "numeric", "numeric"))
  d <- d[d$total >= min_reads, ]; d$key <- paste(d$chr, format(d$start, scientific = FALSE, trim = TRUE), sep = ":"); d })
names(tl) <- libs
keys <- Reduce(intersect, lapply(tl, `[[`, "key"))
X <- sapply(libs, function(s) tl[[s]]$meth[match(keys, tl[[s]]$key)]); N <- sapply(libs, function(s) tl[[s]]$total[match(keys, tl[[s]]$key)])
rm(tl); invisible(gc()); P <- X / N
message(length(keys), " windows with >= ", min_reads, " reads in all ", length(libs), " libraries")

# excess variance per window for a set of libraries with a given grouping into cells
excess <- function(idx, cell) {
  res <- 0; df <- 0
  for (k in unique(cell)) { j <- idx[cell == k]; if (length(j) < 2) next
    res <- res + rowSums((P[, j, drop = FALSE] - rowMeans(P[, j, drop = FALSE]))^2); df <- df + length(j) - 1 }
  p <- rowSums(X[, idx, drop = FALSE]) / rowSums(N[, idx, drop = FALSE])
  list(total = res / df, sampling = p * (1 - p) * rowMeans(1 / N[, idx, drop = FALSE]), df = df)
}
groups <- unique(ss$group)
stat <- function(grp) sapply(groups, function(g) { i <- which(grp == g); e <- excess(i, ss$genetic_group[i]); mean(e$total - e$sampling) })
obs <- stat(ss$group)
byg <- do.call(rbind, lapply(groups, function(g) { i <- which(ss$group == g); e <- excess(i, ss$genetic_group[i]); x <- e$total - e$sampling
  data.frame(group = g, libraries = length(i), df = e$df, mean_total_variance = signif(mean(e$total), 4), mean_sampling_variance = signif(mean(e$sampling), 4),
             mean_excess_variance = signif(mean(x), 4), excess_sd_points = round(100 * sqrt(max(mean(x), 0)), 2),
             pct_windows_excess_positive = round(100 * mean(x > 0), 1)) }))
write.table(byg, file.path(out_dir, "variability-by-group.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# chance distribution: shuffle treatment labels within genetic group
inf <- setdiff(groups, control)
contrast <- function(s) c(infected_minus_control = mean(s[inf]) - s[[control]], setNames(s[inf] - s[[control]], paste0(inf, "_minus_", control)),
                          if (length(inf) == 2) setNames(s[inf[2]] - s[inf[1]], paste0(inf[2], "_minus_", inf[1])))
o <- contrast(obs)
null <- replicate(n_perm, { g <- ss$group; for (k in unique(ss$genetic_group)) { i <- which(ss$genetic_group == k); g[i] <- sample(g[i]) }; contrast(stat(g)) })
tests <- data.frame(comparison = names(o), difference_in_mean_excess_variance = signif(o, 4),
                    permutation_p = signif((1 + rowSums(abs(null) >= abs(o))) / (n_perm + 1), 3),
                    null_sd = signif(apply(null, 1, sd), 3), permutations = n_perm)
write.table(tests, file.path(out_dir, "variability-test.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# most variable windows across all fish, around treatment-by-genetic-group means
cell <- paste(ss$group, ss$genetic_group); e <- excess(seq_along(libs), cell); x <- e$total - e$sampling
top <- order(-x)[1:min(2000, length(x))]
mv <- data.frame(chr = sub(":[0-9]+$", "", keys[top]), start = as.numeric(sub(".*:", "", keys[top])), excess_sd_points = round(100 * sqrt(x[top]), 1),
                 mean_methylation = round(100 * rowSums(X[top, ]) / rowSums(N[top, ]), 1), min_methylation = round(100 * apply(P[top, ], 1, min), 1),
                 max_methylation = round(100 * apply(P[top, ], 1, max), 1), median_reads = apply(N[top, ], 1, median))
write.table(mv, file.path(out_dir, "most-variable-windows.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

plotf <- function() { par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
  barplot(byg$excess_sd_points, names.arg = byg$group, col = c("#3b6fb6", "#d1803a", "#4a9d6f")[seq_len(nrow(byg))], border = NA,
          ylab = "Between-fish SD beyond read sampling (points)", main = "Variability between fish, by group")
  hist(null[1, ], breaks = 40, col = "grey70", border = "white", xlab = "Infected - control, mean excess variance", main = sprintf("Shuffled labels; observed in red (p = %.3g)", tests$permutation_p[1]),
       xlim = range(c(null[1, ], o[1]))); abline(v = o[1], col = "#b84a4a", lwd = 2) }
pdf(file.path(out_dir, "variability.pdf"), width = 10, height = 5); plotf(); invisible(dev.off())
opened <- tryCatch({ png(file.path(out_dir, "variability.png"), width = 1500, height = 750, res = 150, type = if (isTRUE(capabilities("cairo"))) "cairo" else getOption("bitmapType")); TRUE },
                   warning = function(w) FALSE, error = function(e) FALSE)
if (opened) { plotf(); invisible(dev.off()) } else { graphics.off(); unlink(file.path(out_dir, "variability.png")) }
options(width = 200); print(byg, row.names = FALSE); cat("\n"); print(tests, row.names = FALSE)
cat("\nall fish: mean excess SD", round(100 * sqrt(max(mean(x), 0)), 2), "points; windows with excess SD above 10 points:", sum(x > 0.01), "\n")
