# Summarise fragment-length histograms from code/21-insert-size.sh.
#   Rscript code/21-insert-size.R <samples.tsv> <insert-size dir>
# Writes, in that dir:
#   summary.tsv   one row per library: fragments, mean, median, quartiles,
#                 p10/p90, fraction < 150 / < 200 / > 500 bp, sample-sheet
#                 group, global_meth_v2, dup_v2
#   tests.tsv     group differences in each statistic (one-way ANOVA and
#                 Kruskal-Wallis; with and without G1_HK5), and Spearman
#                 correlation of each statistic with global_meth_v2
#   insert-size.png / .pdf  density per library coloured by group, and
#                 median by group
# Base R only. Fragments above MAXLEN sit in one bin (MAXLEN + 1); they
# count toward fractions but are capped in means.
args <- commandArgs(TRUE)
ss <- read.delim(args[1], stringsAsFactors = FALSE)
dir <- args[2]

stat_row <- function(s) {
  h <- read.delim(file.path(dir, paste0(s, ".hist.tsv")))
  h <- h[order(h$insert_size), ]
  n <- sum(h$pairs); cs <- cumsum(h$pairs) / n
  q <- function(p) h$insert_size[which(cs >= p)[1]]
  data.frame(sample = s, fragments = n,
             mean = round(sum(h$insert_size * h$pairs) / n, 2),
             p10 = q(0.10), q25 = q(0.25), median = q(0.5), q75 = q(0.75), p90 = q(0.90),
             mode = h$insert_size[which.max(h$pairs)],
             frac_lt150 = round(sum(h$pairs[h$insert_size < 150]) / n, 5),
             frac_lt200 = round(sum(h$pairs[h$insert_size < 200]) / n, 5),
             frac_gt500 = round(sum(h$pairs[h$insert_size > 500]) / n, 5))
}
st <- do.call(rbind, lapply(ss$sample, stat_row))
keep <- intersect(c("sample", "group", "genetic_group", "sex_sdY", "global_meth_v2", "dup_v2"), names(ss))
st <- merge(ss[, keep], st, by = "sample")
st <- st[order(st$sample), ]
write.table(st, file.path(dir, "summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

stats <- c("mean", "median", "q25", "q75", "p10", "p90", "frac_lt150", "frac_lt200", "frac_gt500")
tests <- list()
for (set in c("all", "no-G1_HK5")) {
  d <- if (set == "all") st else st[st$sample != "G1_HK5", ]
  d$group <- factor(d$group)
  for (v in stats) {
    gm <- tapply(d[[v]], d$group, mean)
    tests[[length(tests) + 1]] <- data.frame(
      libraries = set, statistic = v,
      mean_G1 = signif(gm["G1"], 5), mean_G2 = signif(gm["G2"], 5), mean_G6 = signif(gm["G6"], 5),
      anova_p = signif(anova(lm(d[[v]] ~ d$group))[1, "Pr(>F)"], 4),
      kruskal_p = signif(kruskal.test(d[[v]] ~ d$group)$p.value, 4),
      infected_vs_ctrl_p = signif(t.test(d[[v]][d$group != "G1"], d[[v]][d$group == "G1"])$p.value, 4),
      spearman_rho_global_meth = if ("global_meth_v2" %in% names(d)) round(cor(d[[v]], d$global_meth_v2, method = "spearman"), 3) else NA,
      spearman_p_global_meth = if ("global_meth_v2" %in% names(d)) signif(suppressWarnings(cor.test(d[[v]], d$global_meth_v2, method = "spearman"))$p.value, 4) else NA,
      row.names = NULL)
  }
}
write.table(do.call(rbind, tests), file.path(dir, "tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cols <- c(G1 = "#4C72B0", G2 = "#DD8452", G6 = "#C44E52")
draw <- function() {
  par(mfrow = c(1, 3), mar = c(4.5, 4.5, 2, 1))
  ymax <- 0
  dens <- lapply(st$sample, function(s) {
    h <- read.delim(file.path(dir, paste0(s, ".hist.tsv")))
    h <- h[h$insert_size <= 800, ]
    y <- stats::filter(h$pairs / sum(h$pairs), rep(1 / 5, 5), sides = 2)
    ymax <<- max(ymax, y, na.rm = TRUE)
    list(x = h$insert_size, y = y)
  })
  plot(NA, xlim = c(0, 800), ylim = c(0, ymax), xlab = "Fragment length (bp)", ylab = "Fraction of fragments",
       main = "Fragment length by library")
  for (i in seq_along(dens)) lines(dens[[i]]$x, dens[[i]]$y, col = cols[st$group[i]], lwd = ifelse(st$sample[i] == "G1_HK5", 2.5, 1))
  legend("topright", names(cols), col = cols, lwd = 2, bty = "n")
  for (v in c("median", "frac_lt150")) {
    stripchart(st[[v]] ~ factor(st$group), vertical = TRUE, method = "jitter", pch = 19,
               col = cols, xlab = "", ylab = v, main = v)
    o <- st$sample == "G1_HK5"
    if (any(o)) text(1, st[[v]][o], "HK5", pos = 4, cex = 0.8)
  }
}
png(file.path(dir, "insert-size.png"), width = 1500, height = 500, res = 120); draw(); invisible(dev.off())
pdf(file.path(dir, "insert-size.pdf"), width = 12, height = 4); draw(); invisible(dev.off())
print(st[, c("sample", "group", "fragments", "mean", "median", "q25", "q75", "frac_lt150")])
print(do.call(rbind, tests)[, c("libraries", "statistic", "mean_G1", "mean_G2", "mean_G6", "anova_p", "spearman_rho_global_meth")])
