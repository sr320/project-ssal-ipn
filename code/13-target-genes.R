#!/usr/bin/env Rscript
# Targeted tests on the pre-specified gene list (item C of
# plan/additional-analyses.md). Called by code/13-target-genes.sh:
#   Rscript code/13-target-genes.R data/target-genes.tsv dss_dir out_dir run [run ...]
#
# Reads the all-gene and all-promoter DSS results of each run
# (dss_dir/<unit>-<run>/<contrast>.windows.tsv.gz) and, for the genes on the
# list:
#   - adjusts p-values within the list (Benjamini-Hochberg);
#   - asks whether the list as a whole stands out: its mean absolute test
#     statistic and its number of genes with p < 0.01 are compared with
#     N_SETS random gene sets of the same size drawn from all tested genes.
# The same is done per category. Base R only.
#
# Writes: genes.tsv (every list gene, every run, unit and contrast) and
# set-tests.tsv.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("usage: 13-target-genes.R target-genes.tsv dss_dir out_dir run [run ...]")
tg <- read.delim(args[1], quote = "", stringsAsFactors = FALSE)
dss_dir <- args[2]; out_dir <- args[3]; runs <- args[-(1:3)]
n_sets <- as.integer(Sys.getenv("N_SETS", "10000")); fdr_cut <- as.numeric(Sys.getenv("FDR", "0.05"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE); set.seed(1)

genes <- list(); sets <- list()
for (run in runs) for (unit in c("gene", "promoter")) {
  d <- file.path(dss_dir, paste0(unit, "-", run))
  for (f in list.files(d, pattern = "\\.windows\\.tsv\\.gz$", full.names = TRUE)) {
    contrast <- sub("\\.windows\\.tsv\\.gz$", "", basename(f))
    x <- read.delim(gzfile(f), quote = "", stringsAsFactors = FALSE)
    x <- x[!is.na(x$pval), ]; x$on_list <- x$feature_id %in% tg$feature_id
    l <- x[x$on_list, ]; l$fdr_all_genes <- l$fdr; l$fdr <- NULL
    l$fdr_in_list <- signif(p.adjust(l$pval, "BH"), 4)
    l <- merge(tg[c("feature_id", "category")], l, by = "feature_id")
    mcols <- grep("^meth_", names(l), value = TRUE)
    genes[[length(genes) + 1]] <- cbind(run = run, unit = unit, contrast = contrast,
      l[order(l$pval), c("feature_id", "category", "chr", "start", "end", "biotype", "description")],
      meth_first = l[order(l$pval), mcols[1]], meth_second = l[order(l$pval), mcols[2]],
      l[order(l$pval), c("diff", "stat", "pval", "fdr_in_list", "fdr_all_genes")])
    a <- abs(x$stat); small <- x$pval < 0.01
    set_test <- function(label, on) {
      k <- sum(on); if (k < 5) return(NULL)
      null <- replicate(n_sets, { i <- sample(nrow(x), k); c(mean(a[i]), sum(small[i])) })
      data.frame(run = run, unit = unit, contrast = contrast, set = label, genes_tested = k,
                 fdr_sig_in_list = sum(p.adjust(x$pval[on], "BH") < fdr_cut),
                 p_below_0.01 = sum(small[on]), expected_p_below_0.01 = round(mean(null[2, ]), 2),
                 p_count = signif((1 + sum(null[2, ] >= sum(small[on]))) / (n_sets + 1), 3),
                 mean_abs_stat = round(mean(a[on]), 4), random_sets_mean = round(mean(null[1, ]), 4),
                 p_mean_abs_stat = signif((1 + sum(null[1, ] >= mean(a[on]))) / (n_sets + 1), 3),
                 mean_diff = round(mean(x$diff[on]), 3), mean_diff_all_genes = round(mean(x$diff), 3))
    }
    cat_of <- tg$category[match(x$feature_id, tg$feature_id)]
    sets[[length(sets) + 1]] <- do.call(rbind, c(list(set_test("all list genes", x$on_list)),
      lapply(sort(unique(tg$category)), function(k) set_test(k, !is.na(cat_of) & cat_of == k))))
    message(run, " ", unit, " ", contrast, ": ", sum(x$on_list), " of ", nrow(tg), " list genes tested")
  }
}
genes <- do.call(rbind, genes); sets <- do.call(rbind, sets)
write.table(genes, file.path(out_dir, "genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sets, file.path(out_dir, "set-tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
options(width = 250); print(sets[sets$set == "all list genes", ], row.names = FALSE)
cat("\nlist genes with FDR within the list below", fdr_cut, "\n")
print(genes[genes$fdr_in_list < fdr_cut, c("run", "unit", "contrast", "feature_id", "category", "description", "diff", "pval", "fdr_in_list")], row.names = FALSE)
