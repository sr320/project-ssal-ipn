#!/usr/bin/env Rscript
# Pairwise genetic similarity between fish from the variant tables of
# code/12b-call-variants.sh, and whether it explains the two QC clusters.
#   Rscript code/12-relatedness.R samples.tsv calls_dir out_dir [sample-summary.tsv]
#
# Depth is about 1x per fish per strand set, so genotypes are not called.
# Instead one read is drawn at random per fish per site, and for each pair of
# fish the share of sites where the two drawn alleles differ is computed over
# the sites where both have a read. Related fish share alleles more often, so
# their distance is lower. Sites: SNPs with the minor allele drawn in at
# least MIN_MINOR fish and a read in at least MIN_FISH fish.
#
# Writes: distance.tsv, pairs.tsv, tests.tsv, mds.tsv, relatedness.pdf (+ PNGs).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: 12-relatedness.R samples.tsv calls_dir out_dir [sample-summary.tsv]")
ss <- read.delim(args[1], stringsAsFactors = FALSE); libs <- ss$sample; n <- length(libs)
calls_dir <- args[2]; out_dir <- args[3]; qc_file <- if (length(args) >= 4) args[4] else ""
min_minor <- as.integer(Sys.getenv("MIN_MINOR", "3")); min_fish <- as.integer(Sys.getenv("MIN_FISH", "10"))
n_perm <- as.integer(Sys.getenv("N_PERM", "10000"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE); set.seed(1)

files <- list.files(calls_dir, pattern = "\\.tsv\\.gz$", full.names = TRUE)
if (!length(files)) stop("no variant tables in ", calls_dir)
mism <- matrix(0, n, n, dimnames = list(libs, libs)); both <- mism; sites <- 0; cover <- setNames(numeric(n), libs)
for (f in files) {
  d <- read.delim(gzfile(f), header = FALSE, stringsAsFactors = FALSE, colClasses = "character")
  if (!nrow(d)) next
  ad <- as.matrix(d[, 5:(4 + n)])
  ref <- matrix(suppressWarnings(as.numeric(sub(",.*", "", ad))), nrow(ad)); alt <- matrix(suppressWarnings(as.numeric(sub(".*,", "", ad))), nrow(ad))
  ref[is.na(ref)] <- 0; alt[is.na(alt)] <- 0; tot <- ref + alt
  a <- matrix(NA_integer_, nrow(tot), n)                 # one read per fish: 1 = alternate allele
  has <- tot > 0; a[has] <- rbinom(sum(has), 1, (alt / tot)[has])
  nalt <- rowSums(a == 1, na.rm = TRUE); nobs <- rowSums(!is.na(a))
  keep <- nobs >= min_fish & pmin(nalt, nobs - nalt) >= min_minor
  a <- a[keep, , drop = FALSE]; sites <- sites + sum(keep)
  obs <- !is.na(a); a0 <- a; a0[!obs] <- 0
  b <- crossprod(obs * 1)                                # sites with a read in both
  same <- crossprod(a0) + crossprod((1 - a0) * obs)      # both alternate + both reference
  both <- both + b; mism <- mism + (b - same); cover <- cover + colSums(obs)
  message(basename(f), ": ", nrow(d), " SNPs, ", sum(keep), " used")
}
D <- mism / both; diag(D) <- 0
message(sites, " sites used; sites shared per pair: ", round(min(both[upper.tri(both)])), " to ", round(max(both[upper.tri(both)])))
write.table(data.frame(sample = libs, round(D, 5), check.names = FALSE), file.path(out_dir, "distance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

ut <- which(upper.tri(D), arr.ind = TRUE)
pairs <- data.frame(a = libs[ut[, 1]], b = libs[ut[, 2]], distance = round(D[ut], 5), shared_sites = both[ut])
for (v in c("group", "qc_cluster", "sex_sdY")) pairs[[paste0("same_", v)]] <- ss[[v]][ut[, 1]] == ss[[v]][ut[, 2]]
pairs <- pairs[order(pairs$distance), ]
write.table(pairs, file.path(out_dir, "pairs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Is distance lower within a label than between? Labels are shuffled among fish.
lab_test <- function(v) {
  stat <- function(l) { s <- l[ut[, 1]] == l[ut[, 2]]; mean(D[ut][!s]) - mean(D[ut][s]) }
  obs <- stat(ss[[v]]); null <- replicate(n_perm, stat(sample(ss[[v]])))
  data.frame(label = v, mean_within = round(mean(pairs$distance[pairs[[paste0("same_", v)]]]), 5),
             mean_between = round(mean(pairs$distance[!pairs[[paste0("same_", v)]]]), 5),
             between_minus_within = round(obs, 5), permutation_p = signif((1 + sum(null >= obs)) / (n_perm + 1), 3))
}
tests <- do.call(rbind, lapply(c("qc_cluster", "group", "sex_sdY"), lab_test))

mds <- cmdscale(as.dist(D), k = 3); colnames(mds) <- paste0("MDS", 1:3)
md <- data.frame(sample = libs, ss[c("group", "qc_cluster", "sex_sdY")], round(mds, 5), sites_with_read = cover)
if (nzchar(qc_file) && file.exists(qc_file)) {
  qc <- read.delim(qc_file); md$methylation_PC2 <- qc$PC2[match(libs, qc$sample)]
  for (k in 1:3) tests <- rbind(tests, data.frame(label = paste0("MDS", k, " vs methylation PC2 (correlation)"), mean_within = NA, mean_between = NA,
    between_minus_within = round(cor(mds[, k], md$methylation_PC2), 3), permutation_p = signif(cor.test(mds[, k], md$methylation_PC2)$p.value, 3)))
}
write.table(md, file.path(out_dir, "mds.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(tests, file.path(out_dir, "tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

gl <- unique(ss$group); gcol <- setNames(c("#3b6fb6", "#d1803a", "#4a9d6f", "#8a5aa8")[seq_along(gl)], gl)
plots <- list(
  "mds" = function() { par(mar = c(4.5, 4.5, 3, 1))
    plot(mds[, 1], mds[, 2], col = gcol[ss$group], pch = ifelse(ss$qc_cluster == "A", 19, 17), cex = 1.6, xlab = "MDS1", ylab = "MDS2",
         main = paste0("Genetic distance between fish, ", format(sites, big.mark = ","), " SNPs"))
    text(mds[, 1], mds[, 2], libs, pos = 3, cex = 0.7, xpd = NA)
    legend("topright", c(names(gcol), "QC cluster A", "QC cluster B"), col = c(gcol, "black", "black"), pch = c(rep(15, length(gcol)), 19, 17), bty = "n", cex = 0.8) },
  "clustering" = function() { par(mar = c(2, 4.5, 3, 1))
    plot(hclust(as.dist(D), "average"), labels = paste0(libs, " (", ss$qc_cluster, ")"), main = "Clustering on genetic distance (QC cluster in brackets)", xlab = "", sub = "", ylab = "Share of sites differing") },
  "pair-distances" = function() { par(mar = c(4.5, 4.5, 3, 1))
    hist(pairs$distance, breaks = 40, col = "grey70", border = "white", main = "Pairwise distances (closely related pairs sit apart on the left)", xlab = "Share of sites where the drawn alleles differ")
    rug(pairs$distance[pairs$same_qc_cluster], col = "#b84a4a", lwd = 2); legend("topleft", "pairs within a QC cluster", lwd = 2, col = "#b84a4a", bty = "n") })
pdf(file.path(out_dir, "relatedness.pdf"), width = 8, height = 6.5); for (f in plots) f(); invisible(dev.off())
for (nm in names(plots)) {
  opened <- tryCatch({ png(file.path(out_dir, paste0(nm, ".png")), width = 1200, height = 975, res = 150,
                           type = if (isTRUE(capabilities("cairo"))) "cairo" else getOption("bitmapType")); TRUE }, warning = function(w) FALSE, error = function(e) FALSE)
  if (!opened) { graphics.off(); unlink(file.path(out_dir, paste0(nm, ".png"))); break }
  plots[[nm]](); invisible(dev.off())
}
print(tests, row.names = FALSE); cat("\nclosest pairs\n"); print(head(pairs, 12), row.names = FALSE)
cat("\ndistance: median", median(pairs$distance), "range", range(pairs$distance), "\n")
