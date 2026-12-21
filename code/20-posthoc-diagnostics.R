#!/usr/bin/env Rscript
# Local post-hoc statistical diagnostics for v2 (run from repository root):
#   Rscript code/20-posthoc-diagnostics.R [samples.tsv] [metrics-v2.js]
#
# Base R only. Reproduces the post-hoc checks documented under Deviations in
# plan/preregistration-v2.md and in reports/results-summary.md:
#   1. Design balance across genetic_group x sex_sdY x group strata (and the
#      exact number of unique stratified permutations for n = 17).
#   2. Design-matrix R^2, VIFs, and contrast SE / variance inflation for
#      Model B (group + genetic_group + sex_sdY), Model A (+ global_meth_v2),
#      and Model A + dup_v2 (n = 17, without G1_HK5).
#   3. H1 (global_meth_v2) checks for n = 17 and n = 18: free vs stratified
#      (genetic_group x sex_sdY) permutation p-values, overall and per-group
#      correlations with technical covariates (post-extraction noncpg_v2,
#      cpgDepth, mapping, dup_v2), and five OLS sensitivity models.

args <- commandArgs(trailingOnly = TRUE)
samples_file <- if (length(args) >= 1) args[1] else "data/samples.tsv"
metrics_file <- if (length(args) >= 2) args[2] else "docs/metrics-v2.js"
outlier <- strsplit(Sys.getenv("EXCLUDE", "G1_HK5"), ",")[[1]]
n_perm <- as.integer(Sys.getenv("N_PERM", "20000"))
set.seed(1)

ss <- read.delim(samples_file, stringsAsFactors = FALSE)
mj <- readLines(metrics_file)
num <- function(s, key) {
  l <- grep(paste0('"', s, '"'), mj, value = TRUE)[1]
  if (is.na(l) || !grepl(paste0(key, ": "), l)) return(NA_real_)
  as.numeric(sub(paste0(".*\\b", key, ": ([0-9.]+).*"), "\\1", l))
}

ss$infected <- ss$group != "G1"
ss$depth <- sapply(ss$sample, num, key = "cpgDepth")
ss$mapping <- sapply(ss$sample, num, key = "mapping")
ss$chh_rounded <- sapply(ss$sample, num, key = "chh")
ss$nonCpG <- as.numeric(ss$noncpg_v2)
ss$dup <- as.numeric(ss$dup_v2)
ss$gm <- as.numeric(ss$global_meth_v2)
d17 <- ss[!ss$sample %in% outlier, ]

# ---- 1. Design balance and exact stratified permutation count ----------------
cat("=== 1. DESIGN BALANCE (genetic_group x sex_sdY x group) ===\n")
cat("\nAll 18 libraries:\n")
print(ftable(ss$genetic_group, ss$sex_sdY, ss$group, dnn = c("genetic_group", "sex_sdY", "group")))
cat("\nWithout ", paste(outlier, collapse = ", "), " (n = ", nrow(d17), "):\n", sep = "")
ft17 <- ftable(d17$genetic_group, d17$sex_sdY, d17$group, dnn = c("genetic_group", "sex_sdY", "group"))
print(ft17)
m17 <- as.matrix(ft17)
ways <- apply(m17, 1, function(r) {
  n <- sum(r)
  exp(lgamma(n + 1) - sum(lgamma(r + 1)))
})
cat("Unique permutations per stratum:", paste(round(ways), collapse = ", "), "\n")
cat("Total unique stratified permutations (group within genetic_group x sex_sdY):", round(prod(ways)), "\n")
cat("Total H1 combinations C(17, 5):", round(choose(nrow(d17), sum(!d17$infected))), "\n")

# ---- 2. Collinearity / VIFs and contrast variance inflation -----------------
cat("\n=== 2. MODEL COLLINEARITY & CONTRAST VARIANCE INFLATION (n = ", nrow(d17), ") ===\n", sep = "")
d_mod <- data.frame(
  group = factor(d17$group),
  genetic_group = factor(d17$genetic_group),
  sex_sdY = factor(d17$sex_sdY),
  global_meth_v2 = d17$gm - mean(d17$gm),
  dup_v2 = d17$dup - mean(d17$dup)
)

r2_of <- function(rhs, y) {
  mm <- model.matrix(as.formula(paste("~", rhs)), data = d_mod)
  fit <- lm.fit(mm, y)
  1 - sum(fit$residuals^2) / sum((y - mean(y))^2)
}

cat(sprintf("R^2 of global_meth_v2 ~ group (3-level)                   : %.3f\n", r2_of("group", d_mod$global_meth_v2)))
cat(sprintf("R^2 of global_meth_v2 ~ infected (binary)                 : %.3f\n",
            1 - sum(lm.fit(cbind(1, as.numeric(d17$infected)), d_mod$global_meth_v2)$residuals^2) / sum((d_mod$global_meth_v2 - mean(d_mod$global_meth_v2))^2)))
cat(sprintf("R^2 of global_meth_v2 ~ group + genetic_group + sex_sdY   : %.3f\n", r2_of("group + genetic_group + sex_sdY", d_mod$global_meth_v2)))
cat(sprintf("R^2 of dup_v2         ~ group (3-level)                   : %.3f\n", r2_of("group", d_mod$dup_v2)))
cat(sprintf("R^2 of dup_v2         ~ group + genetic_group + sex_sdY   : %.3f\n", r2_of("group + genetic_group + sex_sdY", d_mod$dup_v2)))

vifs_for <- function(rhs) {
  mm <- model.matrix(as.formula(paste("~", rhs)), data = d_mod)
  cn <- colnames(mm)
  non_int <- setdiff(seq_len(ncol(mm)), which(cn == "(Intercept)"))
  do.call(rbind, lapply(non_int, function(k) {
    yk <- mm[, k]; others <- mm[, setdiff(non_int, k), drop = FALSE]
    r2k <- 1 - sum(lm.fit(cbind(1, others), yk)$residuals^2) / sum((yk - mean(yk))^2)
    data.frame(term = cn[k], r2 = round(r2k, 3), vif = round(1 / (1 - r2k), 2))
  }))
}

contr_se <- function(rhs) {
  mm <- model.matrix(as.formula(paste("~", rhs)), data = d_mod)
  cn <- colnames(mm)
  inv <- solve(crossprod(mm))
  cs <- list(
    "G2 vs G1" = as.numeric(cn == "groupG2"),
    "G6 vs G1" = as.numeric(cn == "groupG6"),
    "G6 vs G2" = as.numeric(cn == "groupG6") - as.numeric(cn == "groupG2")
  )
  sapply(cs, function(cv) sqrt(drop(t(cv) %*% inv %*% cv)))
}

models <- list(
  "Model B" = "group + genetic_group + sex_sdY",
  "Model A" = "group + genetic_group + sex_sdY + global_meth_v2",
  "Model A + dup_v2" = "group + genetic_group + sex_sdY + global_meth_v2 + dup_v2"
)
se_base <- contr_se(models[["Model B"]])
for (mn in names(models)) {
  cat("\n---", mn, ":", models[[mn]], "---\n")
  print(vifs_for(models[[mn]]), row.names = FALSE)
}
cat("\nContrast SE multiplier sqrt(c^T (X^T X)^-1 c) and variance inflation vs Model B:\n")
se_mat <- sapply(models, contr_se)
se_df <- data.frame(
  contrast = rownames(se_mat),
  se_Model_B = round(se_mat[, "Model B"], 3),
  se_Model_A = round(se_mat[, "Model A"], 3),
  var_infl_A_vs_B = round((se_mat[, "Model A"] / se_mat[, "Model B"])^2, 2),
  se_Model_A_dup = round(se_mat[, "Model A + dup_v2"], 3),
  var_infl_Adup_vs_B = round((se_mat[, "Model A + dup_v2"] / se_mat[, "Model B"])^2, 2),
  row.names = NULL
)
print(se_df, row.names = FALSE)

# ---- 3. H1 diagnostics (n = 17 and n = 18) -----------------------------------
cat("\n=== 3. H1 DIAGNOSTICS (global_meth_v2, N_PERM = ", n_perm, ") ===\n", sep = "")
free_perm_p <- function(y, g) {
  obs <- mean(y[g]) - mean(y[!g]); k <- sum(g)
  d <- replicate(n_perm, { i <- sample.int(length(y), k); mean(y[i]) - mean(y[-i]) })
  (1 + sum(abs(d) >= abs(obs) - 1e-12)) / (n_perm + 1)
}
strat_perm_p <- function(y, g, strata) {
  obs <- mean(y[g]) - mean(y[!g])
  idx_list <- split(seq_along(y), strata, drop = TRUE)
  d <- replicate(n_perm, {
    gp <- g
    for (ii in idx_list) if (length(ii) > 1) gp[ii] <- g[ii[sample.int(length(ii))]]
    mean(y[gp]) - mean(y[!gp])
  })
  (1 + sum(abs(d) >= abs(obs) - 1e-12)) / (n_perm + 1)
}

coef_or_na <- function(cf, term, col) if (term %in% rownames(cf)) cf[term, col] else NA_real_

specs <- list(
  primary_post_noncpg = gm ~ infected + nonCpG + depth + sex_sdY + genetic_group,
  plus_mapping = gm ~ infected + nonCpG + depth + sex_sdY + genetic_group + mapping,
  infected_plus_mapping = gm ~ infected + mapping,
  plus_dup = gm ~ infected + nonCpG + depth + sex_sdY + genetic_group + dup,
  plus_mapping_and_dup = gm ~ infected + nonCpG + depth + sex_sdY + genetic_group + mapping + dup
)

for (lab in c("without G1_HK5", "all 18")) {
  dat <- if (lab == "all 18") ss else d17
  obs <- mean(dat$gm[dat$infected]) - mean(dat$gm[!dat$infected])
  strata <- interaction(dat$genetic_group, dat$sex_sdY, drop = TRUE)
  pf <- free_perm_p(dat$gm, dat$infected)
  ps <- strat_perm_p(dat$gm, dat$infected, strata)
  cat(sprintf("\n--- %s (n = %d) ---\n", lab, nrow(dat)))
  cat(sprintf("Observed infected - control = %.3f points | free perm p = %.4f | stratified perm p (genetic_group x sex_sdY) = %.4f\n", obs, pf, ps))

  cat("\nCorrelations with global_meth_v2:\n")
  covs <- c("nonCpG", "chh_rounded", "depth", "mapping", "dup")
  tc <- do.call(rbind, lapply(covs, function(cv) {
    x <- dat[[cv]]
    row <- data.frame(
      covariate = cv,
      r_overall = round(cor(dat$gm, x), 3),
      p_overall = round(cor.test(dat$gm, x)$p.value, 4)
    )
    for (gr in c("G1", "G2", "G6")) {
      gi <- dat$group == gr
      row[[paste0("r_", gr)]] <- if (sd(x[gi]) > 0) round(cor(dat$gm[gi], x[gi]), 3) else NA_real_
    }
    row
  }))
  print(tc, row.names = FALSE)

  cat("\nOLS sensitivity models:\n")
  ts <- do.call(rbind, lapply(names(specs), function(mn) {
    m <- lm(specs[[mn]], data = dat)
    sm <- summary(m); cf <- sm$coefficients
    data.frame(
      model = mn,
      df = sm$df[2],
      inf_diff = round(coef_or_na(cf, "infectedTRUE", "Estimate"), 3),
      inf_p = round(coef_or_na(cf, "infectedTRUE", "Pr(>|t|)"), 4),
      nonCpG = round(coef_or_na(cf, "nonCpG", "Estimate"), 3),
      nonCpG_p = round(coef_or_na(cf, "nonCpG", "Pr(>|t|)"), 4),
      mapping = round(coef_or_na(cf, "mapping", "Estimate"), 3),
      mapping_p = round(coef_or_na(cf, "mapping", "Pr(>|t|)"), 4),
      dup = round(coef_or_na(cf, "dup", "Estimate"), 3),
      dup_p = round(coef_or_na(cf, "dup", "Pr(>|t|)"), 4)
    )
  }))
  options(width = 200)
  print(ts, row.names = FALSE)
}
cat("\nGroup means of unique mapping efficiency (without G1_HK5):\n")
print(round(tapply(d17$mapping, d17$group, mean), 2))
cat("\nGroup means of dup_v2 (without G1_HK5):\n")
print(round(tapply(d17$dup, d17$group, mean), 2))
cat("\nGroup means of post-extraction noncpg_v2 (without G1_HK5):\n")
print(round(tapply(d17$nonCpG, d17$group, mean), 4))
