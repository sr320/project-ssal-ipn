#!/usr/bin/env Rscript
# Unmethylated (UMR) and low-methylated (LMR) regions in the pooled reference
# methylome. Called by code/17-low-meth-regions.sh:
#   Rscript code/17-low-meth-regions.R cpgs.tsv.gz features_dir out_dir
#
# The segmentation follows MethylSeekR (Burger et al. 2013, NAR 41:e155):
#   - methylation at each CpG is smoothed with its two neighbours (pooled reads
#     over the three CpGs); neighbours further than MAX_GAP bp away are not used
#     and end a run, so a region never spans an uncovered stretch;
#   - consecutive CpGs with smoothed methylation below M_CUT form a candidate;
#   - the minimum CpGs per region is the smallest k for which candidates with
#     k or more CpGs in data with methylation shuffled among CpGs of the same
#     chromosome (NPERM shuffles, averaged) number at most FDR times those in
#     the real data;
#   - regions with UMR_CPGS or more CpGs are UMRs (CpG-rich, typically
#     promoters), the rest LMRs (CpG-poor, typically distal regulatory sites).
# CpG counts are of CpGs that passed the read filter and the polymorphic-CpG
# mask, not of all CpGs in the genome. Partially methylated domains are not
# modelled: CpG methylation is 84.6% with 5% of CpGs below 20%, as in tissues
# without them. Base R only.
#
# Writes to out_dir:
#   regions.tsv.gz     chr, start (0-based), end, class, CpGs, length, pooled
#                      methylation (ref, G1, G2, G6), annotation, distance to
#                      the nearest protein-coding gene start, that gene
#   regions.bed.gz     chr, start, end, name (class), score (methylation x 10)
#   fdr.tsv            candidates by minimum CpGs, real and shuffled, and FDR
#   summary.tsv        per class: count, size, methylation, annotation shares
#   promoters.tsv      protein-coding promoters overlapping a UMR, an LMR, either
#   regions.pdf, regions.png

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: 17-low-meth-regions.R cpgs.tsv.gz features_dir out_dir")
cpg_file <- args[1]; feat_dir <- args[2]; out_dir <- args[3]
m_cut <- as.numeric(Sys.getenv("M_CUT", "0.5"))
fdr_cut <- as.numeric(Sys.getenv("FDR", "0.05"))
max_gap <- as.numeric(Sys.getenv("MAX_GAP", "1000"))
umr_cpgs <- as.integer(Sys.getenv("UMR_CPGS", "30"))
nperm <- as.integer(Sys.getenv("NPERM", "3"))
max_k <- 60
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
wt <- function(d, f) write.table(d, f, sep = "\t", quote = FALSE, row.names = FALSE)
wgz <- function(d, f, ...) { g <- gzfile(f, "w"); write.table(d, g, sep = "\t", quote = FALSE, row.names = FALSE, ...); close(g) }

# ---- CpGs (sorted by chromosome and position) ----------------------------------
cls <- c("character", "numeric", rep("numeric", 8))
d <- if (requireNamespace("data.table", quietly = TRUE)) {
  as.data.frame(data.table::fread(cmd = paste("gzip -dc", shQuote(cpg_file)), colClasses = cls))
} else read.delim(gzfile(cpg_file), colClasses = cls)
o <- order(d$chr, d$pos); if (is.unsorted(o)) d <- d[o, ]
n <- nrow(d); message(n, " CpGs")
chr <- d$chr; pos <- d$pos
brk <- c(TRUE, chr[-1] != chr[-n] | diff(pos) > max_gap)      # first CpG of a block
prev_ok <- !brk; next_ok <- c(!brk[-1], FALSE)

smooth <- function(m, t) {
  sm <- m + ifelse(prev_ok, c(0, m[-n]), 0) + ifelse(next_ok, c(m[-1], 0), 0)
  st <- t + ifelse(prev_ok, c(0, t[-n]), 0) + ifelse(next_ok, c(t[-1], 0), 0)
  sm / st
}
runs <- function(m, t) {                 # start and end index of runs below the cut
  cand <- smooth(m, t) < m_cut
  new <- brk | c(TRUE, cand[-1] != cand[-n])
  s <- which(new); e <- c(s[-1] - 1L, n)
  k <- cand[s]; list(start = s[k], end = e[k])
}
count_ge <- function(r) { len <- r$end - r$start + 1L; sapply(seq_len(max_k), function(k) sum(len >= k)) }

real <- runs(d$meth_ref, d$total_ref)
obs <- count_ge(real)
set.seed(1)
blocks <- split(seq_len(n), factor(chr, levels = unique(chr)))
null <- rowMeans(sapply(seq_len(nperm), function(i) {
  idx <- unlist(lapply(blocks, function(b) b[sample.int(length(b))]), use.names = FALSE)
  count_ge(runs(d$meth_ref[idx], d$total_ref[idx]))
}))
fdr <- data.frame(min_cpgs = seq_len(max_k), regions_real = obs, regions_shuffled = round(null, 1),
                  fdr = round(pmin(1, null / pmax(obs, 1)), 4))
wt(fdr, file.path(out_dir, "fdr.tsv"))
k_min <- fdr$min_cpgs[which(fdr$fdr <= fdr_cut)[1]]
if (is.na(k_min)) stop("no minimum region size reaches FDR ", fdr_cut, " up to ", max_k, " CpGs")
message("minimum CpGs per region at FDR <= ", fdr_cut, ": ", k_min)

# ---- regions --------------------------------------------------------------------
len <- real$end - real$start + 1L
keep <- len >= k_min; s <- real$start[keep]; e <- real$end[keep]
rsum <- function(x) { cs <- c(0, cumsum(x)); cs[e + 1] - cs[s] }
pct <- function(mc, tc) round(100 * rsum(d[[mc]]) / rsum(d[[tc]]), 2)
r <- data.frame(chr = chr[s], start = pos[s] - 1, end = pos[e] + 1, cpgs = e - s + 1L, stringsAsFactors = FALSE)
r$class <- ifelse(r$cpgs >= umr_cpgs, "UMR", "LMR")
r$length <- r$end - r$start
r$meth_ref <- pct("meth_ref", "total_ref"); r$reads_ref <- rsum(d$total_ref)
for (g in c("G1", "G2", "G6")) r[[paste0("meth_", g)]] <- pct(paste0("meth_", g), paste0("total_", g))
message(nrow(r), " regions: ", sum(r$class == "UMR"), " UMRs, ", sum(r$class == "LMR"), " LMRs")

# ---- annotation ----------------------------------------------------------------------
rd <- function(f) read.delim(file.path(feat_dir, f), quote = "", stringsAsFactors = FALSE)
genes <- rd("gene.features.tsv"); prom <- rd("promoter.features.tsv")
pc <- genes$biotype == "protein_coding"
overlaps <- function(qc, qs, qe, sc, ss, se) {   # 0-based half-open queries, 1-based closed subjects
  hit <- logical(length(qc))
  for (ch in intersect(unique(qc), unique(sc))) {
    qi <- which(qc == ch); si <- which(sc == ch); o <- order(ss[si])
    st <- ss[si][o]; en <- cummax(se[si][o])
    j <- findInterval(qe[qi], st)                   # subjects starting at or before the query end
    hit[qi] <- j > 0 & en[pmax(j, 1)] >= qs[qi] + 1
  }
  hit
}
in_prom <- overlaps(r$chr, r$start, r$end, prom$chr[pc], prom$start[pc], prom$end[pc])
in_gene <- overlaps(r$chr, r$start, r$end, genes$chr[pc], genes$start[pc], genes$end[pc])
r$annotation <- ifelse(in_prom, "promoter", ifelse(in_gene, "gene body", "intergenic"))

tss <- data.frame(chr = genes$chr[pc], pos = ifelse(genes$strand[pc] == "-", genes$end[pc], genes$start[pc]),
                  id = genes$feature_id[pc], stringsAsFactors = FALSE)
r$tss_distance <- NA_real_; r$nearest_gene <- NA_character_
mid <- (r$start + r$end) / 2
for (ch in intersect(unique(r$chr), unique(tss$chr))) {
  qi <- which(r$chr == ch); t <- tss[tss$chr == ch, ]; t <- t[order(t$pos), ]
  j <- findInterval(mid[qi], t$pos); lo <- pmax(j, 1); hi <- pmin(j + 1, nrow(t))
  dlo <- abs(mid[qi] - t$pos[lo]); dhi <- abs(mid[qi] - t$pos[hi])
  pick <- ifelse(dlo <= dhi, lo, hi)
  r$tss_distance[qi] <- round(pmin(dlo, dhi)); r$nearest_gene[qi] <- t$id[pick]
}
r <- r[order(r$chr, r$start), c("chr", "start", "end", "class", "cpgs", "length", "meth_ref", "reads_ref",
                                "meth_G1", "meth_G2", "meth_G6", "annotation", "tss_distance", "nearest_gene")]
wgz(r, file.path(out_dir, "regions.tsv.gz"))
wgz(data.frame(r$chr, r$start, r$end, r$class, round(10 * r$meth_ref)), file.path(out_dir, "regions.bed.gz"), col.names = FALSE)

# ---- summaries -------------------------------------------------------------------------
summ1 <- function(x, name) data.frame(class = name, regions = nrow(x),
  median_cpgs = median(x$cpgs), median_length_bp = median(x$length), total_mb = round(sum(x$length) / 1e6, 2),
  median_meth = round(median(x$meth_ref), 1),
  pct_promoter = round(100 * mean(x$annotation == "promoter"), 1), pct_gene_body = round(100 * mean(x$annotation == "gene body"), 1),
  pct_intergenic = round(100 * mean(x$annotation == "intergenic"), 1),
  pct_within_1kb_of_tss = round(100 * mean(x$tss_distance <= 1000, na.rm = TRUE), 1),
  median_tss_distance_bp = median(x$tss_distance, na.rm = TRUE),
  meth_G1 = round(mean(x$meth_G1, na.rm = TRUE), 2), meth_G2 = round(mean(x$meth_G2, na.rm = TRUE), 2),
  meth_G6 = round(mean(x$meth_G6, na.rm = TRUE), 2))
summ <- rbind(summ1(r, "all"), summ1(r[r$class == "UMR", ], "UMR"), summ1(r[r$class == "LMR", ], "LMR"))
summ$min_cpgs <- k_min; summ$m_cut <- m_cut; summ$cpgs_used <- n
wt(summ, file.path(out_dir, "summary.tsv")); print(summ, row.names = FALSE)

pp <- prom[pc, ]
pu <- overlaps(pp$chr, pp$start - 1, pp$end, r$chr[r$class == "UMR"], r$start[r$class == "UMR"] + 1, r$end[r$class == "UMR"])
pl <- overlaps(pp$chr, pp$start - 1, pp$end, r$chr[r$class == "LMR"], r$start[r$class == "LMR"] + 1, r$end[r$class == "LMR"])
ps <- data.frame(promoters = nrow(pp), with_umr = sum(pu), with_lmr_only = sum(pl & !pu), with_either = sum(pu | pl),
                 pct_with_umr = round(100 * mean(pu), 1), pct_with_either = round(100 * mean(pu | pl), 1))
wt(ps, file.path(out_dir, "promoters.tsv")); print(ps, row.names = FALSE)

# ---- plots ------------------------------------------------------------------------------
plot_scatter <- function() {
  col <- ifelse(r$class == "UMR", "#2c6e9e60", "#c0703a40")
  plot(r$cpgs, r$meth_ref, log = "x", pch = 16, cex = 0.3, col = col, xlab = "CpGs in region (log scale)",
       ylab = "Pooled methylation (%)", main = sprintf("%d UMRs and %d LMRs", sum(r$class == "UMR"), sum(r$class == "LMR")))
  abline(v = umr_cpgs, lty = 3)
}
pdf(file.path(out_dir, "regions.pdf"), width = 10, height = 4.5); par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
plot_scatter()
fl <- function(x) pmax(x, 0.5)                    # log axis: zero counts drawn at 0.5
plot(fdr$min_cpgs, fl(fdr$regions_real), log = "y", type = "l", lwd = 2, xlab = "Minimum CpGs per region", ylab = "Candidate regions",
     main = sprintf("FDR %.2f reached at %d CpGs", fdr_cut, k_min), ylim = range(fl(c(fdr$regions_real, fdr$regions_shuffled))))
lines(fdr$min_cpgs, fl(fdr$regions_shuffled), lwd = 2, lty = 2, col = "grey40"); abline(v = k_min, lty = 3)
legend("topright", c("real", "shuffled"), lty = c(1, 2), lwd = 2, col = c("black", "grey40"), bty = "n")
tab <- table(factor(r$class, c("UMR", "LMR")), factor(r$annotation, c("promoter", "gene body", "intergenic")))
barplot(t(100 * prop.table(tab, 1)), beside = FALSE, col = c("#2c6e9e", "#8fb3cf", "#d9d9d9"), ylab = "Regions (%)",
        main = "Location", legend.text = TRUE, args.legend = list(x = "topright", bty = "n", cex = 0.8))
invisible(dev.off())
png(file.path(out_dir, "regions.png"), width = 1400, height = 1000, res = 200); plot_scatter(); invisible(dev.off())
