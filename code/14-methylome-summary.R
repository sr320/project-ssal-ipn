#!/usr/bin/env Rscript
# Tables and plots for the pooled reference methylome. Called by
# code/14-pool-methylome.sh:
#   Rscript code/14-methylome-summary.R samples.tsv features_dir out_dir
# Uses the tables that script wrote into out_dir (coverage.tsv,
# methylation-histogram.tsv, profile-gene-start.tsv, profile-gene-body.tsv)
# and the per-library gene and promoter counts, summed over the libraries
# that are not in EXCLUDE. Base R only.
#
# Writes: gene-methylation.tsv.gz (promoter and gene body methylation per
# gene), biotype-summary.tsv, methylation-classes.tsv, methylome.pdf (+ PNGs).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: 14-methylome-summary.R samples.tsv features_dir out_dir")
ss <- read.delim(args[1], stringsAsFactors = FALSE); feat_dir <- args[2]; out_dir <- args[3]
exclude <- strsplit(Sys.getenv("EXCLUDE", "G1_HK5"), ",")[[1]]
min_reads <- as.integer(Sys.getenv("MIN_GENE_READS", "50"))
libs <- setdiff(ss$sample, exclude)

pool_counts <- function(unit) {
  f <- read.delim(file.path(feat_dir, paste0(unit, ".features.tsv")), quote = "", stringsAsFactors = FALSE)
  m <- numeric(nrow(f)); t <- m; n <- m
  for (s in libs) {
    d <- read.delim(gzfile(file.path(feat_dir, unit, paste0(s, ".tsv.gz"))), header = FALSE,
                    col.names = c("unit", "index", "meth", "total", "cpgs"))
    i <- match(d$index, f$index); m[i] <- m[i] + d$meth; t[i] <- t[i] + d$total; n[i] <- pmax(n[i], d$cpgs)
  }
  data.frame(f, meth = m, total = t, cpgs = n)
}
g <- pool_counts("gene"); p <- pool_counts("promoter")
gm <- data.frame(g[c("feature_id", "chr", "start", "end", "strand", "biotype", "description")],
  gene_body_reads = g$total, gene_body_cpgs = g$cpgs, gene_body_methylation = round(100 * g$meth / g$total, 2),
  promoter_reads = p$total, promoter_cpgs = p$cpgs, promoter_methylation = round(100 * p$meth / p$total, 2))
gm$gene_body_methylation[g$total < min_reads] <- NA; gm$promoter_methylation[p$total < min_reads] <- NA
gz <- gzfile(file.path(out_dir, "gene-methylation.tsv.gz"), "w"); write.table(gm, gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)

cls <- function(x) c(n = sum(!is.na(x)), pct_below_20 = round(100 * mean(x < 20, na.rm = TRUE), 1),
                     pct_20_to_80 = round(100 * mean(x >= 20 & x <= 80, na.rm = TRUE), 1), pct_above_80 = round(100 * mean(x > 80, na.rm = TRUE), 1),
                     median = round(median(x, na.rm = TRUE), 1))
bt <- names(sort(table(gm$biotype), decreasing = TRUE)); bt <- bt[table(gm$biotype)[bt] >= 100]
bs <- do.call(rbind, lapply(c("all genes", bt), function(b) { d <- if (b == "all genes") gm else gm[gm$biotype == b, ]
  data.frame(biotype = b, genes = nrow(d), setNames(as.list(cls(d$promoter_methylation)), paste0("promoter_", names(cls(1)))),
             setNames(as.list(cls(d$gene_body_methylation)), paste0("gene_body_", names(cls(1))))) }))
write.table(bs, file.path(out_dir, "biotype-summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cov <- read.delim(file.path(out_dir, "coverage.tsv")); h <- read.delim(file.path(out_dir, "methylation-histogram.tsv"))
mc <- do.call(rbind, lapply(unique(h$pool), function(k) { d <- h[h$pool == k, ]; n <- sum(d$cpgs)
  data.frame(pool = k, cpgs_ge10 = n, pct_below_20 = round(100 * sum(d$cpgs[d$bin_start_pct < 20]) / n, 2),
             pct_20_to_80 = round(100 * sum(d$cpgs[d$bin_start_pct >= 20 & d$bin_start_pct < 80]) / n, 2),
             pct_above_80 = round(100 * sum(d$cpgs[d$bin_start_pct >= 80]) / n, 2)) }))
write.table(mc, file.path(out_dir, "methylation-classes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
ps <- read.delim(file.path(out_dir, "profile-gene-start.tsv")); pb <- read.delim(file.path(out_dir, "profile-gene-body.tsv"))
pc <- gm[gm$biotype == "protein_coding", ]
r <- suppressWarnings(cor(pc$promoter_methylation, pc$gene_body_methylation, use = "complete.obs", method = "spearman"))

plots <- list(
  "cpg-methylation-distribution" = function() { par(mar = c(4.5, 4.5, 3, 1)); d <- h[h$pool == "ref", ]
    barplot(d$cpgs / 1e6, names.arg = d$bin_start_pct, col = "grey60", border = NA, xlab = "CpG methylation (%), 5-point bins",
            ylab = "CpGs (millions)", main = sprintf("CpG methylation, pooled libraries, CpGs with 10 or more reads (%.1f million)", sum(d$cpgs) / 1e6)) },
  "profile-gene-start" = function() { par(mar = c(4.5, 4.5, 3, 1))
    plot(ps$position_bp, ps$methylation_pct, type = "l", lwd = 2, col = "#3b6fb6", xlab = "Position relative to gene start (bp, in direction of transcription)",
         ylab = "CpG methylation (%)", main = "Methylation around the start of protein-coding genes"); abline(v = 0, lty = 3) },
  "profile-gene-body" = function() { par(mar = c(4.5, 4.5, 3, 1))
    plot(pb$gene_body_pct, pb$methylation_pct, type = "l", lwd = 2, col = "#3b6fb6", xlab = "Position along gene (%, start to end)",
         ylab = "CpG methylation (%)", main = "Methylation along protein-coding genes of 2 kb or more") },
  "promoter-methylation" = function() { par(mar = c(4.5, 4.5, 3, 1))
    hist(pc$promoter_methylation, breaks = 50, col = "grey60", border = "white", xlab = "Promoter methylation (%)",
         main = sprintf("Promoters of protein-coding genes (%s with %d or more reads)", format(sum(!is.na(pc$promoter_methylation)), big.mark = ","), min_reads)) },
  "promoter-vs-gene-body" = function() { par(mar = c(4.5, 4.5, 3, 1)); k <- which(!is.na(pc$promoter_methylation) & !is.na(pc$gene_body_methylation)); if (length(k) > 20000) k <- sample(k, 20000)
    plot(pc$promoter_methylation[k], pc$gene_body_methylation[k], pch = 16, cex = 0.3, col = "#00000030", xlab = "Promoter methylation (%)", ylab = "Gene body methylation (%)",
         main = sprintf("Protein-coding genes, Spearman r = %.2f", r)) })
pdf(file.path(out_dir, "methylome.pdf"), width = 8, height = 6); for (f in plots) f(); invisible(dev.off())
for (nm in names(plots)) {
  opened <- tryCatch({ png(file.path(out_dir, paste0(nm, ".png")), width = 1200, height = 900, res = 150,
                           type = if (isTRUE(capabilities("cairo"))) "cairo" else getOption("bitmapType")); TRUE }, warning = function(w) FALSE, error = function(e) FALSE)
  if (!opened) { graphics.off(); unlink(file.path(out_dir, paste0(nm, ".png"))); break }
  plots[[nm]](); invisible(dev.off())
}
options(width = 220); print(cov, row.names = FALSE); cat("\n"); print(mc, row.names = FALSE); cat("\n"); print(bs, row.names = FALSE)
cat("\ngene start profile: minimum", min(ps$methylation_pct), "at", ps$position_bp[which.min(ps$methylation_pct)], "bp; at -5 kb", ps$methylation_pct[1], "; at +5 kb", tail(ps$methylation_pct, 1), "\n")
cat("promoter vs gene body, protein-coding, Spearman r =", round(r, 3), "\n")
