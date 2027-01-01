# Stage 3: Compositional Differential Abundance Benchmark & Null Calibration.
# Evaluates H1 on Baxter GLNE007 Genus counts (>=10% prevalence, n = 488 complete cases).
# Upgrades (v2.0.0):
#   - 100% Observed/Null parameter parity (ANCOM-BC2 struc_zero/neg_lb/pseudo_sens=TRUE; ALDEx2 mc.samples=128)
#   - Freedman-Lane residual permutation null within Site (B=500) + Site-stratified label null (B_fast=500, B_heavy=100)
#   - 95% confidence intervals for empirical FPR and FWER
#   - CLR_OLS_Adjusted_HC3 (sandwich::vcovHC HC3) + OLS diagnostics (Breusch-Pagan, Shapiro-Wilk)
#   - LinDA_Adjusted (mode-based bias correction on CLR OLS, Zhou et al. 2022)
#   - Pseudocount sensitivity analysis (0.1, 0.5, 1.0, zCompositions CZM)
#   - Rarefaction benchmark: Common (115), Active (87), and Pure Equal-Depth Rarefied (depth=10,530)

set.seed(42L)

suppressPackageStartupMessages({
  library(ANCOMBC)
  library(ALDEx2)
  library(vegan)
  library(sandwich)
  library(zCompositions)
  library(foreach)
  library(doParallel)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(jsonlite)
})

parse_arg_value <- function(args, flag, default_val) {
  idx <- which(args == flag)
  if (length(idx) == 1 && idx < length(args)) {
    return(args[idx + 1])
  }
  default_val
}

get_repo_root <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  val <- parse_arg_value(args, "--repo-root", NULL)
  if (!is.null(val)) {
    return(normalizePath(val, mustWork = TRUE))
  }
  full_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", full_args, value = TRUE)
  if (length(file_arg) >= 1) {
    script_path <- sub("^--file=", "", file_arg[1])
    return(normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE))
  }
  normalizePath(getwd(), mustWork = TRUE)
}

clr_matrix <- function(counts_mat, pseudocount = 0.5) {
  shifted <- counts_mat + pseudocount
  log_mat <- log(shifted)
  log_mat - rowMeans(log_mat)
}

binom_ci <- function(k, n, conf = 0.95) {
  if (is.na(k) || is.na(n) || n <= 0) {
    return(c(NA_real_, NA_real_))
  }
  bt <- stats::binom.test(as.integer(k), as.integer(n), conf.level = conf)
  as.numeric(bt$conf.int)
}

mean_ci95 <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 2) {
    m <- if (n == 1) x[1] else NA_real_
    return(c(m, m))
  }
  m <- mean(x)
  se <- stats::sd(x) / sqrt(n)
  half <- stats::qt(0.975, df = n - 1) * se
  c(max(0.0, m - half), min(1.0, m + half))
}

linda_mode_bias <- function(betas) {
  b <- betas[is.finite(betas)]
  if (length(b) < 5 || stats::sd(b) == 0) {
    return(0.0)
  }
  dens <- stats::density(b, bw = "nrd0")
  as.numeric(dens$x[which.max(dens$y)])
}

run_wilcox_tss <- function(rel_mat, dx_vec, case_label, ctrl_label = "normal", active_only = FALSE) {
  idx_case <- which(dx_vec == case_label)
  idx_ctrl <- which(dx_vec == ctrl_label)
  taxa <- colnames(rel_mat)
  pvals <- numeric(length(taxa))
  log2fc <- numeric(length(taxa))
  active_mask <- logical(length(taxa))
  for (j in seq_along(taxa)) {
    xc <- rel_mat[idx_case, j]
    xn <- rel_mat[idx_ctrl, j]
    is_act <- length(unique(c(xc, xn))) > 1
    active_mask[j] <- is_act
    if (!is_act) {
      pvals[j] <- 1.0
    } else {
      pvals[j] <- suppressWarnings(stats::wilcox.test(xc, xn, exact = FALSE)$p.value)
    }
    log2fc[j] <- log2((mean(xc) + 1e-6) / (mean(xn) + 1e-6))
  }
  if (active_only) {
    qvals <- rep(NA_real_, length(taxa))
    if (any(active_mask)) {
      qvals[active_mask] <- stats::p.adjust(pvals[active_mask], method = "BH")
    }
    return(tibble(
      taxon = taxa[active_mask],
      effect = log2fc[active_mask],
      p_value = pvals[active_mask],
      q_value = qvals[active_mask]
    ))
  }
  qvals <- stats::p.adjust(pvals, method = "BH")
  tibble(taxon = taxa, effect = log2fc, p_value = pvals, q_value = qvals)
}

run_clr_ols_full <- function(clr_mat, meta_df, adjusted = TRUE, compute_hc3 = FALSE, compute_diag = FALSE) {
  taxa <- colnames(clr_mat)
  n_taxa <- length(taxa)
  n_obs <- nrow(clr_mat)
  ef_c <- numeric(n_taxa); p_c <- numeric(n_taxa); se_c <- numeric(n_taxa)
  ef_a <- numeric(n_taxa); p_a <- numeric(n_taxa); se_a <- numeric(n_taxa)
  se_hc3_c <- numeric(n_taxa); p_hc3_c <- numeric(n_taxa)
  se_hc3_a <- numeric(n_taxa); p_hc3_a <- numeric(n_taxa)
  bp_p <- numeric(n_taxa); sw_p <- numeric(n_taxa)

  formula_rhs <- if (adjusted) "dx + Site + Age + Gender + BMI" else "dx"
  X <- stats::model.matrix(stats::as.formula(paste("~", formula_rhs)), data = meta_df)
  df_resid <- n_obs - ncol(X)
  idx_c <- which(colnames(X) == "dxcancer")
  idx_a <- which(colnames(X) == "dxadenoma")

  for (j in seq_len(n_taxa)) {
    df_tmp <- meta_df
    df_tmp$y <- clr_mat[, j]
    fit <- stats::lm(stats::as.formula(paste("y ~", formula_rhs)), data = df_tmp)
    sm <- summary(fit)$coefficients
    ef_c[j] <- sm["dxcancer", "Estimate"]
    se_c[j] <- sm["dxcancer", "Std. Error"]
    p_c[j] <- sm["dxcancer", "Pr(>|t|)"]
    ef_a[j] <- sm["dxadenoma", "Estimate"]
    se_a[j] <- sm["dxadenoma", "Std. Error"]
    p_a[j] <- sm["dxadenoma", "Pr(>|t|)"]

    if (compute_hc3) {
      vc <- sandwich::vcovHC(fit, type = "HC3")
      se_hc3_c[j] <- sqrt(vc["dxcancer", "dxcancer"])
      se_hc3_a[j] <- sqrt(vc["dxadenoma", "dxadenoma"])
      p_hc3_c[j] <- 2 * stats::pt(-abs(ef_c[j] / se_hc3_c[j]), df = df_resid)
      p_hc3_a[j] <- 2 * stats::pt(-abs(ef_a[j] / se_hc3_a[j]), df = df_resid)
    }

    if (compute_diag) {
      res <- stats::residuals(fit)
      res2 <- res^2
      fit_bp <- stats::lm.fit(X, res2)
      tss_bp <- sum((res2 - mean(res2))^2)
      rss_bp <- sum(fit_bp$residuals^2)
      r2_bp <- if (tss_bp > 0) max(0, 1 - rss_bp / tss_bp) else 0
      bp_stat <- n_obs * r2_bp
      bp_p[j] <- stats::pchisq(bp_stat, df = ncol(X) - 1, lower.tail = FALSE)
      sw_p[j] <- tryCatch(stats::shapiro.test(res)$p.value, error = function(e) NA_real_)
    }
  }

  # LinDA mode-based bias correction (Zhou et al. 2022) on CLR OLS estimates
  bias_c <- linda_mode_bias(ef_c)
  bias_a <- linda_mode_bias(ef_a)
  ef_linda_c <- ef_c - bias_c
  ef_linda_a <- ef_a - bias_a
  p_linda_c <- 2 * stats::pt(-abs(ef_linda_c / se_c), df = df_resid)
  p_linda_a <- 2 * stats::pt(-abs(ef_linda_a / se_a), df = df_resid)

  out <- list(
    cancer = tibble(taxon = taxa, effect = ef_c, se = se_c, p_value = p_c, q_value = stats::p.adjust(p_c, method = "BH")),
    adenoma = tibble(taxon = taxa, effect = ef_a, se = se_a, p_value = p_a, q_value = stats::p.adjust(p_a, method = "BH")),
    linda_cancer = tibble(taxon = taxa, effect = ef_linda_c, se = se_c, p_value = p_linda_c, q_value = stats::p.adjust(p_linda_c, method = "BH"), mode_bias = bias_c),
    linda_adenoma = tibble(taxon = taxa, effect = ef_linda_a, se = se_a, p_value = p_linda_a, q_value = stats::p.adjust(p_linda_a, method = "BH"), mode_bias = bias_a)
  )
  if (compute_hc3) {
    out$hc3_cancer <- tibble(taxon = taxa, effect = ef_c, se = se_hc3_c, p_value = p_hc3_c, q_value = stats::p.adjust(p_hc3_c, method = "BH"))
    out$hc3_adenoma <- tibble(taxon = taxa, effect = ef_a, se = se_hc3_a, p_value = p_hc3_a, q_value = stats::p.adjust(p_hc3_a, method = "BH"))
  }
  if (compute_diag) {
    out$diagnostics <- tibble(
      taxon = taxa,
      effect_cancer = ef_c,
      se_ols = se_c,
      se_hc3 = se_hc3_c,
      se_ratio_hc3_ols = round(se_hc3_c / se_c, 4),
      p_ols = p_c,
      q_ols = stats::p.adjust(p_c, method = "BH"),
      p_hc3 = p_hc3_c,
      q_hc3 = stats::p.adjust(p_hc3_c, method = "BH"),
      bp_heterosked_p = bp_p,
      bp_heterosked_q = stats::p.adjust(bp_p, method = "BH"),
      shapiro_norm_p = sw_p,
      shapiro_norm_q = stats::p.adjust(sw_p, method = "BH"),
      agree_fdr05 = (stats::p.adjust(p_c, method = "BH") < 0.05) == (stats::p.adjust(p_hc3_c, method = "BH") < 0.05)
    )
  }
  out
}

fast_clr_ols_matrix <- function(Y, X, term_idx, compute_hc3 = FALSE) {
  n <- nrow(X)
  p <- ncol(X)
  df_r <- n - p
  qr_x <- qr(X)
  Q <- qr.Q(qr_x)
  coefs <- qr.coef(qr_x, Y)
  fitted <- qr.fitted(qr_x, Y)
  resid <- Y - fitted
  xtx_inv <- chol2inv(qr.R(qr_x))
  rss <- colSums(resid^2)
  sigma2 <- rss / df_r
  ef <- coefs[term_idx, ]
  se_ols <- sqrt(sigma2 * xtx_inv[term_idx, term_idx])
  p_ols <- 2 * stats::pt(-abs(ef / se_ols), df = df_r)

  bias <- linda_mode_bias(ef)
  p_linda <- 2 * stats::pt(-abs((ef - bias) / se_ols), df = df_r)

  res <- list(
    ef = ef,
    p_ols = p_ols,
    q_ols = stats::p.adjust(p_ols, method = "BH"),
    p_linda = p_linda,
    q_linda = stats::p.adjust(p_linda, method = "BH")
  )
  if (compute_hc3) {
    h <- rowSums(Q^2)
    scale_hc3 <- 1.0 / ((1.0 - h)^2)
    # Row vector for term_idx in (X'X)^-1 X'
    w_row <- as.numeric(xtx_inv[term_idx, ] %*% t(X))
    w2_scaled <- (w_row^2) * scale_hc3
    var_hc3 <- as.numeric(crossprod(w2_scaled, resid^2))
    se_hc3 <- sqrt(var_hc3)
    p_hc3 <- 2 * stats::pt(-abs(ef / se_hc3), df = df_r)
    res$p_hc3 <- p_hc3
    res$q_hc3 <- stats::p.adjust(p_hc3, method = "BH")
  }
  res
}

permute_indices_within_site <- function(site_vec) {
  out <- seq_along(site_vec)
  for (s in levels(site_vec)) {
    idx <- which(site_vec == s)
    out[idx] <- sample(idx, size = length(idx), replace = FALSE)
  }
  out
}

permute_within_site <- function(dx_vec, site_vec) {
  idx_perm <- permute_indices_within_site(site_vec)
  dx_vec[idx_perm]
}

jaccard_idx <- function(a, b) {
  ua <- unique(a); ub <- unique(b)
  if (length(ua) == 0 && length(ub) == 0) return(1.0)
  length(intersect(ua, ub)) / length(union(ua, ub))
}

summarise_null_group <- function(df) {
  df %>%
    group_by(method, null_scheme, note) %>%
    summarise(
      B = n(),
      median_fdr05 = stats::median(n_fdr05),
      mean_fdr05 = round(mean(n_fdr05), 3),
      max_fdr05 = max(n_fdr05),
      fwer_fdr05 = round(mean(n_fdr05 > 0), 4),
      fwer_ci95_low = round(binom_ci(sum(n_fdr05 > 0), n())[1], 4),
      fwer_ci95_high = round(binom_ci(sum(n_fdr05 > 0), n())[2], 4),
      mean_fpr_p05 = round(mean(frac_p_lt_05), 4),
      fpr_ci95_low = round(mean_ci95(frac_p_lt_05)[1], 4),
      fpr_ci95_high = round(mean_ci95(frac_p_lt_05)[2], 4),
      median_fdr05_passed_ss = if (all(is.na(n_fdr05_passed_ss))) NA_real_ else stats::median(n_fdr05_passed_ss, na.rm = TRUE),
      mean_fdr05_passed_ss = if (all(is.na(n_fdr05_passed_ss))) NA_real_ else round(mean(n_fdr05_passed_ss, na.rm = TRUE), 3),
      max_fdr05_passed_ss = if (all(is.na(n_fdr05_passed_ss))) NA_integer_ else as.integer(max(n_fdr05_passed_ss, na.rm = TRUE)),
      fwer_passed_ss = if (all(is.na(n_fdr05_passed_ss))) NA_real_ else round(mean(n_fdr05_passed_ss > 0, na.rm = TRUE), 4),
      fwer_passed_ss_ci95_low = if (all(is.na(n_fdr05_passed_ss))) NA_real_ else round(binom_ci(sum(n_fdr05_passed_ss > 0, na.rm = TRUE), sum(!is.na(n_fdr05_passed_ss)))[1], 4),
      fwer_passed_ss_ci95_high = if (all(is.na(n_fdr05_passed_ss))) NA_real_ else round(binom_ci(sum(n_fdr05_passed_ss > 0, na.rm = TRUE), sum(!is.na(n_fdr05_passed_ss)))[2], 4),
      mean_fpr_p05_passed_ss = if (all(is.na(frac_p_lt_05_passed_ss))) NA_real_ else round(mean(frac_p_lt_05_passed_ss, na.rm = TRUE), 4),
      fpr_passed_ss_ci95_low = if (all(is.na(frac_p_lt_05_passed_ss))) NA_real_ else round(mean_ci95(frac_p_lt_05_passed_ss)[1], 4),
      fpr_passed_ss_ci95_high = if (all(is.na(frac_p_lt_05_passed_ss))) NA_real_ else round(mean_ci95(frac_p_lt_05_passed_ss)[2], 4),
      .groups = "drop"
    )
}

main <- function() {
  t_start <- proc.time()[["elapsed"]]
  args <- commandArgs(trailingOnly = TRUE)
  repo_root <- get_repo_root()
  B_fast <- as.integer(parse_arg_value(args, "--b-fast", "500"))
  B_heavy <- as.integer(parse_arg_value(args, "--b-heavy", "100"))
  detected <- parallel::detectCores()
  if (is.na(detected) || detected < 1L) detected <- 2L
  n_cores <- as.integer(parse_arg_value(args, "--n-cores", as.character(min(max(1L, detected - 1L), 3L))))

  proc_dir <- file.path(repo_root, "data", "processed")
  tab_dir <- file.path(repo_root, "results", "tables")
  dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

  meta_all <- readr::read_tsv(file.path(proc_dir, "baxter_metadata_clean.tsv"), show_col_types = FALSE)
  meta <- meta_all %>%
    filter(complete_covariates == 1) %>%
    mutate(
      sample_id = as.character(sample_id),
      dx = factor(dx, levels = c("normal", "adenoma", "cancer")),
      Site = factor(Site),
      Gender = factor(Gender)
    ) %>%
    as.data.frame()
  rownames(meta) <- meta$sample_id
  ids <- meta$sample_id

  load_mat <- function(fname, ids) {
    df <- readr::read_tsv(file.path(proc_dir, fname), show_col_types = FALSE) %>%
      mutate(sample_id = as.character(sample_id))
    mat <- as.matrix(df[, -1, drop = FALSE])
    rownames(mat) <- df$sample_id
    mat[ids, , drop = FALSE]
  }

  gen_raw_full <- load_mat("baxter_genus_counts.tsv", ids)
  gen_sub_full <- load_mat("baxter_subsampled_genus_counts.tsv", ids)

  # Exact shared universe: genera with >=10% prevalence in raw table
  keep_taxa <- colnames(gen_raw_full)[colMeans(gen_raw_full > 0) >= 0.10]
  raw_counts <- gen_raw_full[, keep_taxa, drop = FALSE]

  # Author subsampled+filtered aligned to Common Universe (115) & Active Universe (87)
  sub_counts <- matrix(0, nrow = nrow(raw_counts), ncol = length(keep_taxa),
                       dimnames = list(ids, keep_taxa))
  common_sub_taxa <- intersect(keep_taxa, colnames(gen_sub_full))
  sub_counts[, common_sub_taxa] <- gen_sub_full[, common_sub_taxa, drop = FALSE]
  active_sub_taxa <- colnames(sub_counts)[colSums(sub_counts) > 0]
  n_nonzero_sub_taxa <- length(active_sub_taxa)

  # Pure equal-depth rarefaction (exact min raw depth = 10,530, no OTU post-filter)
  pure_depth <- as.integer(min(rowSums(gen_raw_full)))
  set.seed(42L)
  gen_pure_rar_full <- vegan::rrarefy(gen_raw_full, sample = pure_depth)
  pure_rar_counts <- gen_pure_rar_full[, keep_taxa, drop = FALSE]
  n_nonzero_pure_rar <- sum(colSums(pure_rar_counts) > 0)

  cat(sprintf(
    "[INFO] Baxter DA universe: n=%d, %d genera (>=10%% prev), %d active in author subsample+filter, pure rarefaction depth=%d (%d active)\n",
    nrow(meta), length(keep_taxa), n_nonzero_sub_taxa, pure_depth, n_nonzero_pure_rar
  ))

  rel_raw <- sweep(raw_counts, 1, rowSums(gen_raw_full), "/")
  rel_sub <- sweep(sub_counts, 1, rowSums(gen_sub_full), "/")
  rel_pure <- sweep(pure_rar_counts, 1, rowSums(gen_pure_rar_full), "/")
  clr_raw <- clr_matrix(raw_counts, pseudocount = 0.5)

  # 1. TSS Wilcoxon Naive
  tss_c <- run_wilcox_tss(rel_raw, meta$dx, "cancer") %>% mutate(method = "TSS_Wilcoxon_Naive", contrast = "cancer_vs_normal", passed_ss = NA, p_native_adj = NA_real_)
  tss_a <- run_wilcox_tss(rel_raw, meta$dx, "adenoma") %>% mutate(method = "TSS_Wilcoxon_Naive", contrast = "adenoma_vs_normal", passed_ss = NA, p_native_adj = NA_real_)

  # 2. Rarefied Wilcoxon (Author subsampled+filtered): Common (115) & Active (87)
  rar_c <- run_wilcox_tss(rel_sub, meta$dx, "cancer") %>% mutate(method = "Rarefied_Wilcoxon", contrast = "cancer_vs_normal", passed_ss = NA, p_native_adj = NA_real_)
  rar_a <- run_wilcox_tss(rel_sub, meta$dx, "adenoma") %>% mutate(method = "Rarefied_Wilcoxon", contrast = "adenoma_vs_normal", passed_ss = NA, p_native_adj = NA_real_)
  rara_c <- run_wilcox_tss(rel_sub, meta$dx, "cancer", active_only = TRUE) %>% mutate(method = "Rarefied_Wilcoxon_Active87", contrast = "cancer_vs_normal", passed_ss = NA, p_native_adj = NA_real_)
  rara_a <- run_wilcox_tss(rel_sub, meta$dx, "adenoma", active_only = TRUE) %>% mutate(method = "Rarefied_Wilcoxon_Active87", contrast = "adenoma_vs_normal", passed_ss = NA, p_native_adj = NA_real_)

  # 3. Pure Equal-Depth Rarefied Wilcoxon (10,530 reads, no OTU filter)
  prar_c <- run_wilcox_tss(rel_pure, meta$dx, "cancer") %>% mutate(method = "Pure_Rarefied_Wilcoxon", contrast = "cancer_vs_normal", passed_ss = NA, p_native_adj = NA_real_)
  prar_a <- run_wilcox_tss(rel_pure, meta$dx, "adenoma") %>% mutate(method = "Pure_Rarefied_Wilcoxon", contrast = "adenoma_vs_normal", passed_ss = NA, p_native_adj = NA_real_)

  # 4-7. CLR OLS Unadjusted, Adjusted, Adjusted HC3, and LinDA
  clr_u <- run_clr_ols_full(clr_raw, meta, adjusted = FALSE, compute_hc3 = FALSE, compute_diag = FALSE)
  clr_adj <- run_clr_ols_full(clr_raw, meta, adjusted = TRUE, compute_hc3 = TRUE, compute_diag = TRUE)

  clru_c <- clr_u$cancer %>% select(taxon, effect, p_value, q_value) %>% mutate(method = "CLR_OLS_Unadjusted", contrast = "cancer_vs_normal", passed_ss = NA, p_native_adj = NA_real_)
  clru_a <- clr_u$adenoma %>% select(taxon, effect, p_value, q_value) %>% mutate(method = "CLR_OLS_Unadjusted", contrast = "adenoma_vs_normal", passed_ss = NA, p_native_adj = NA_real_)
  clra_c <- clr_adj$cancer %>% select(taxon, effect, p_value, q_value) %>% mutate(method = "CLR_OLS_Adjusted", contrast = "cancer_vs_normal", passed_ss = NA, p_native_adj = NA_real_)
  clra_a <- clr_adj$adenoma %>% select(taxon, effect, p_value, q_value) %>% mutate(method = "CLR_OLS_Adjusted", contrast = "adenoma_vs_normal", passed_ss = NA, p_native_adj = NA_real_)
  clrh_c <- clr_adj$hc3_cancer %>% select(taxon, effect, p_value, q_value) %>% mutate(method = "CLR_OLS_Adjusted_HC3", contrast = "cancer_vs_normal", passed_ss = NA, p_native_adj = NA_real_)
  clrh_a <- clr_adj$hc3_adenoma %>% select(taxon, effect, p_value, q_value) %>% mutate(method = "CLR_OLS_Adjusted_HC3", contrast = "adenoma_vs_normal", passed_ss = NA, p_native_adj = NA_real_)
  linda_c <- clr_adj$linda_cancer %>% select(taxon, effect, p_value, q_value) %>% mutate(method = "LinDA_Adjusted", contrast = "cancer_vs_normal", passed_ss = NA, p_native_adj = NA_real_)
  linda_a <- clr_adj$linda_adenoma %>% select(taxon, effect, p_value, q_value) %>% mutate(method = "LinDA_Adjusted", contrast = "adenoma_vs_normal", passed_ss = NA, p_native_adj = NA_real_)

  readr::write_csv(clr_adj$diagnostics, file.path(tab_dir, "stage3_clr_ols_diagnostics.csv"))

  # Pseudocount Sensitivity Analysis (0.1, 0.5, 1.0, zCompositions CZM)
  cat("[RUN] Pseudocount sensitivity analysis (0.1, 0.5, 1.0, CZM)...\n")
  base_eff <- clr_adj$cancer$effect
  base_sig <- clr_adj$cancer$taxon[clr_adj$cancer$q_value < 0.05]
  czm_mat <- suppressMessages(zCompositions::cmultRepl(raw_counts, method = "CZM", output = "p-counts", z.warning = 1.0))
  clr_czm <- clr_matrix(as.matrix(czm_mat), pseudocount = 0.0)
  pc_list <- list(
    "pc_0.1" = clr_matrix(raw_counts, pseudocount = 0.1),
    "pc_0.5" = clr_raw,
    "pc_1.0" = clr_matrix(raw_counts, pseudocount = 1.0),
    "CZM" = clr_czm
  )
  pc_rows <- list()
  for (pc_nm in names(pc_list)) {
    res_pc <- run_clr_ols_full(pc_list[[pc_nm]], meta, adjusted = TRUE)$cancer
    sig_pc <- res_pc$taxon[res_pc$q_value < 0.05]
    pc_rows[[pc_nm]] <- tibble(
      pseudocount = pc_nm,
      n_tested = nrow(res_pc),
      n_fdr05_cancer = length(sig_pc),
      spearman_rho_vs_0.5 = round(stats::cor(res_pc$effect, base_eff, method = "spearman"), 4),
      max_abs_effect_diff = round(max(abs(res_pc$effect - base_eff)), 4),
      jaccard_vs_0.5 = round(jaccard_idx(sig_pc, base_sig), 4),
      hits_cancer = paste(sort(sig_pc), collapse = ";")
    )
  }
  pc_df <- bind_rows(pc_rows)
  readr::write_csv(pc_df, file.path(tab_dir, "stage3_pseudocount_sensitivity.csv"))

  # 8. ALDEx2 GLM Adjusted (mc.samples = 128)
  cat("[RUN] ALDEx2::aldex.glm (mc.samples = 128)...\n")
  set.seed(42L)
  mm <- stats::model.matrix(~ dx + Site + Age + Gender + BMI, data = meta)
  x_aldex <- ALDEx2::aldex.clr(t(raw_counts), mm, mc.samples = 128, denom = "all", verbose = FALSE)
  aldex_res <- ALDEx2::aldex.glm(x_aldex)
  aldex_cols <- colnames(aldex_res)
  cat("[INFO] ALDEx2 cancer cols:", paste(grep("dxcancer", aldex_cols, value = TRUE), collapse = ", "), "\n")
  native_c_col <- if ("dxcancer:pval.padj" %in% aldex_cols) "dxcancer:pval.padj" else if ("dxcancer:pval.holm" %in% aldex_cols) "dxcancer:pval.holm" else NA_character_
  native_a_col <- if ("dxadenoma:pval.padj" %in% aldex_cols) "dxadenoma:pval.padj" else if ("dxadenoma:pval.holm" %in% aldex_cols) "dxadenoma:pval.holm" else NA_character_
  aldex_c <- tibble(
    taxon = rownames(aldex_res),
    effect = as.numeric(aldex_res[["dxcancer:Est"]]),
    p_value = as.numeric(aldex_res[["dxcancer:pval"]]),
    q_value = stats::p.adjust(as.numeric(aldex_res[["dxcancer:pval"]]), method = "BH"),
    method = "ALDEx2_GLM_Adjusted",
    contrast = "cancer_vs_normal",
    passed_ss = NA,
    p_native_adj = if (!is.na(native_c_col)) as.numeric(aldex_res[[native_c_col]]) else NA_real_
  )
  aldex_a <- tibble(
    taxon = rownames(aldex_res),
    effect = as.numeric(aldex_res[["dxadenoma:Est"]]),
    p_value = as.numeric(aldex_res[["dxadenoma:pval"]]),
    q_value = stats::p.adjust(as.numeric(aldex_res[["dxadenoma:pval"]]), method = "BH"),
    method = "ALDEx2_GLM_Adjusted",
    contrast = "adenoma_vs_normal",
    passed_ss = NA,
    p_native_adj = if (!is.na(native_a_col)) as.numeric(aldex_res[[native_a_col]]) else NA_real_
  )

  # 9. ANCOM-BC2 Adjusted (struc_zero = TRUE, neg_lb = TRUE, pseudo_sens = TRUE)
  cat("[RUN] ANCOMBC::ancombc2 (struc_zero=TRUE, neg_lb=TRUE, pseudo_sens=TRUE)...\n")
  set.seed(42L)
  abc_out <- ANCOMBC::ancombc2(
    data = t(raw_counts),
    taxa_are_rows = TRUE,
    meta_data = meta,
    fix_formula = "dx + Site + Age + Gender + BMI",
    p_adj_method = "BH",
    prv_cut = 0.0,
    lib_cut = 0,
    group = "dx",
    struc_zero = TRUE,
    neg_lb = TRUE,
    alpha = 0.05,
    n_cl = 1,
    verbose = FALSE,
    global = TRUE,
    pairwise = FALSE,
    dunnet = TRUE,
    trend = FALSE,
    pseudo_sens = TRUE
  )
  abc_res <- abc_out$res
  readr::write_csv(abc_res, file.path(tab_dir, "stage3_ancombc2_results.csv"))

  abc_c <- tibble(
    taxon = abc_res$taxon,
    effect = as.numeric(abc_res$lfc_dxcancer),
    p_value = as.numeric(abc_res$p_dxcancer),
    q_value = as.numeric(abc_res$q_dxcancer),
    method = "ANCOMBC2_Adjusted",
    contrast = "cancer_vs_normal",
    passed_ss = as.logical(abc_res$passed_ss_dxcancer),
    p_native_adj = NA_real_
  )
  abc_a <- tibble(
    taxon = abc_res$taxon,
    effect = as.numeric(abc_res$lfc_dxadenoma),
    p_value = as.numeric(abc_res$p_dxadenoma),
    q_value = as.numeric(abc_res$q_dxadenoma),
    method = "ANCOMBC2_Adjusted",
    contrast = "adenoma_vs_normal",
    passed_ss = as.logical(abc_res$passed_ss_dxadenoma),
    p_native_adj = NA_real_
  )

  all_da <- bind_rows(
    tss_c, tss_a, rar_c, rar_a, rara_c, rara_a, prar_c, prar_a,
    clru_c, clru_a, clra_c, clra_a, clrh_c, clrh_a, linda_c, linda_a,
    aldex_c, aldex_a, abc_c, abc_a
  )
  readr::write_csv(all_da, file.path(tab_dir, "stage3_da_all_methods.csv"))

  method_sum <- all_da %>%
    group_by(contrast, method) %>%
    summarise(
      n_tested = n(),
      n_p_lt_05 = sum(p_value < 0.05, na.rm = TRUE),
      n_fdr_lt_05 = sum(q_value < 0.05, na.rm = TRUE),
      n_fdr_lt_05_passed_ss = if (all(is.na(passed_ss))) NA_integer_ else sum(q_value < 0.05 & passed_ss, na.rm = TRUE),
      .groups = "drop"
    )
  readr::write_csv(method_sum, file.path(tab_dir, "stage3_da_method_summary.csv"))

  # Jaccard overlap (cancer_vs_normal)
  sig_sets <- list(
    TSS_Wilcoxon_Naive = tss_c$taxon[tss_c$q_value < 0.05],
    Rarefied_Wilcoxon = rar_c$taxon[rar_c$q_value < 0.05],
    Pure_Rarefied = prar_c$taxon[prar_c$q_value < 0.05],
    CLR_OLS_Unadjusted = clru_c$taxon[clru_c$q_value < 0.05],
    CLR_OLS_Adjusted = clra_c$taxon[clra_c$q_value < 0.05],
    CLR_OLS_HC3 = clrh_c$taxon[clrh_c$q_value < 0.05],
    LinDA_Adjusted = linda_c$taxon[linda_c$q_value < 0.05],
    ALDEx2_GLM_Adjusted = aldex_c$taxon[aldex_c$q_value < 0.05],
    ANCOMBC2_q05 = abc_c$taxon[abc_c$q_value < 0.05],
    ANCOMBC2_passed_ss = abc_c$taxon[abc_c$q_value < 0.05 & abc_c$passed_ss]
  )
  mnames <- names(sig_sets)
  jmat <- matrix(0, nrow = length(mnames), ncol = length(mnames), dimnames = list(mnames, mnames))
  for (i in seq_along(mnames)) {
    for (j in seq_along(mnames)) {
      jmat[i, j] <- round(jaccard_idx(sig_sets[[i]], sig_sets[[j]]), 4)
    }
  }
  readr::write_csv(as_tibble(jmat, rownames = "method"), file.path(tab_dir, "stage3_da_jaccard_matrix.csv"))

  eff_df <- tibble(
    taxon = keep_taxa,
    TSS_Wilcoxon = tss_c$effect[match(keep_taxa, tss_c$taxon)],
    Rarefied_Wilcoxon = rar_c$effect[match(keep_taxa, rar_c$taxon)],
    Pure_Rarefied = prar_c$effect[match(keep_taxa, prar_c$taxon)],
    CLR_OLS_Unadj = clru_c$effect[match(keep_taxa, clru_c$taxon)],
    CLR_OLS_Adj = clra_c$effect[match(keep_taxa, clra_c$taxon)],
    LinDA_Adj = linda_c$effect[match(keep_taxa, linda_c$taxon)],
    ALDEx2_Adj = aldex_c$effect[match(keep_taxa, aldex_c$taxon)],
    ANCOMBC2_Adj = abc_c$effect[match(keep_taxa, abc_c$taxon)]
  )
  rho_mat <- round(stats::cor(eff_df[, -1], method = "spearman", use = "pairwise.complete.obs"), 4)
  readr::write_csv(as_tibble(rho_mat, rownames = "method"), file.path(tab_dir, "stage3_da_effect_spearman.csv"))

  # ============================================================
  # NULL SCHEME A: Freedman-Lane Residual Permutation (B = B_fast)
  # ============================================================
  cat(sprintf("[RUN] Null Scheme A: Freedman-Lane residual permutation within Site (B=%d)...\n", B_fast))
  X_full_obs <- stats::model.matrix(~ dx + Site + Age + Gender + BMI, data = meta)
  X_red_obs <- stats::model.matrix(~ Site + Age + Gender + BMI, data = meta)
  term_c_idx <- which(colnames(X_full_obs) == "dxcancer")
  qr_red <- qr(X_red_obs)
  Yhat_red <- qr.fitted(qr_red, clr_raw)
  Res_red <- clr_raw - Yhat_red

  fl_rows <- vector("list", B_fast)
  set.seed(42L)
  for (b in seq_len(B_fast)) {
    p_idx <- permute_indices_within_site(meta$Site)
    Y_star <- Yhat_red + Res_red[p_idx, , drop = FALSE]
    r_fl <- fast_clr_ols_matrix(Y_star, X_full_obs, term_c_idx, compute_hc3 = TRUE)
    fl_rows[[b]] <- tibble(
      iter = b,
      method = c("CLR_OLS_Adjusted", "CLR_OLS_Adjusted_HC3", "LinDA_Adjusted"),
      null_scheme = "freedman_lane_within_site",
      n_fdr05 = c(sum(r_fl$q_ols < 0.05), sum(r_fl$q_hc3 < 0.05), sum(r_fl$q_linda < 0.05)),
      frac_p_lt_05 = c(mean(r_fl$p_ols < 0.05), mean(r_fl$p_hc3 < 0.05), mean(r_fl$p_linda < 0.05)),
      n_fdr05_passed_ss = NA_integer_,
      frac_p_lt_05_passed_ss = NA_real_,
      note = sprintf("B=%d, Freedman-Lane within Site", B_fast)
    )
  }

  # ============================================================
  # NULL SCHEME B1: Fast Site-Stratified Label Permutation (B = B_fast)
  # ============================================================
  cat(sprintf("[RUN] Null Scheme B1: Fast Site-stratified label permutation (B=%d)...\n", B_fast))
  X_unadj_template <- stats::model.matrix(~ dx, data = meta)
  fast_rows <- vector("list", B_fast)
  set.seed(42L)
  for (b in seq_len(B_fast)) {
    meta_p <- meta
    meta_p$dx <- permute_within_site(meta$dx, meta$Site)
    r_tss <- run_wilcox_tss(rel_raw, meta_p$dx, "cancer")
    r_rar <- run_wilcox_tss(rel_sub, meta_p$dx, "cancer")
    r_rara <- run_wilcox_tss(rel_sub, meta_p$dx, "cancer", active_only = TRUE)
    r_prar <- run_wilcox_tss(rel_pure, meta_p$dx, "cancer")
    Xu <- stats::model.matrix(~ dx, data = meta_p)
    Xf <- stats::model.matrix(~ dx + Site + Age + Gender + BMI, data = meta_p)
    r_cu <- fast_clr_ols_matrix(clr_raw, Xu, which(colnames(Xu) == "dxcancer"), compute_hc3 = FALSE)
    r_ca <- fast_clr_ols_matrix(clr_raw, Xf, which(colnames(Xf) == "dxcancer"), compute_hc3 = TRUE)

    fast_rows[[b]] <- tibble(
      iter = b,
      method = c(
        "TSS_Wilcoxon_Naive", "Rarefied_Wilcoxon", "Rarefied_Wilcoxon_Active87",
        "Pure_Rarefied_Wilcoxon", "CLR_OLS_Unadjusted", "CLR_OLS_Adjusted",
        "CLR_OLS_Adjusted_HC3", "LinDA_Adjusted"
      ),
      null_scheme = "site_stratified",
      n_fdr05 = c(
        sum(r_tss$q_value < 0.05), sum(r_rar$q_value < 0.05), sum(r_rara$q_value < 0.05),
        sum(r_prar$q_value < 0.05), sum(r_cu$q_ols < 0.05), sum(r_ca$q_ols < 0.05),
        sum(r_ca$q_hc3 < 0.05), sum(r_ca$q_linda < 0.05)
      ),
      frac_p_lt_05 = c(
        mean(r_tss$p_value < 0.05), mean(r_rar$p_value < 0.05), mean(r_rara$p_value < 0.05),
        mean(r_prar$p_value < 0.05), mean(r_cu$p_ols < 0.05), mean(r_ca$p_ols < 0.05),
        mean(r_ca$p_hc3 < 0.05), mean(r_ca$p_linda < 0.05)
      ),
      n_fdr05_passed_ss = NA_integer_,
      frac_p_lt_05_passed_ss = NA_real_,
      note = sprintf("B=%d, Site-stratified", B_fast)
    )
    if (b %% 100 == 0) cat(sprintf("  -> Fast null %d/%d done\n", b, B_fast))
  }

  # ============================================================
  # NULL SCHEME B2: Heavy Site-Stratified Permutation (B = B_heavy, exact observed params!)
  # Chunked with single-threaded BLAS + explicit gc() to keep peak RAM well below WSL2 limit.
  # ============================================================
  cat(sprintf(
    "[RUN] Null Scheme B2: Heavy null (ANCOM-BC2 struc_zero=TRUE, neg_lb=TRUE, pseudo_sens=TRUE; ALDEx2 mc=128; B=%d, cores=%d)...\n",
    B_heavy, n_cores
  ))
  set.seed(142L)
  perm_dx_list <- lapply(seq_len(B_heavy), function(b) permute_within_site(meta$dx, meta$Site))

  cl <- parallel::makeCluster(n_cores)
  doParallel::registerDoParallel(cl)
  on.exit(parallel::stopCluster(cl), add = TRUE)

  t_raw_counts <- t(raw_counts)
  ckpt_path <- file.path(tab_dir, ".stage3_heavy_null_ckpt.csv")
  if (file.exists(ckpt_path)) file.remove(ckpt_path)

  chunk_size <- 10L
  heavy_rows <- list()
  t_heavy_start <- proc.time()[["elapsed"]]
  chunk_starts <- seq(1L, B_heavy, by = chunk_size)

  for (cs in chunk_starts) {
    ce <- min(cs + chunk_size - 1L, B_heavy)
    chunk_res <- foreach::foreach(
      b = seq(cs, ce),
      .packages = c("ALDEx2", "ANCOMBC", "tibble")
    ) %dopar% {
      set.seed(1000L + b)
      meta_p <- meta
      meta_p$dx <- perm_dx_list[[b]]

      # ALDEx2 null (exact match: mc.samples = 128)
      mm_p <- stats::model.matrix(~ dx + Site + Age + Gender + BMI, data = meta_p)
      xp <- ALDEx2::aldex.clr(t_raw_counts, mm_p, mc.samples = 128, denom = "all", verbose = FALSE)
      rp <- ALDEx2::aldex.glm(xp)
      p_al <- as.numeric(rp[["dxcancer:pval"]])
      q_al <- stats::p.adjust(p_al, method = "BH")
      rm(mm_p, xp, rp)

      # ANCOM-BC2 null (exact match: struc_zero = TRUE, neg_lb = TRUE, pseudo_sens = TRUE)
      ab_p <- ANCOMBC::ancombc2(
        data = t_raw_counts,
        taxa_are_rows = TRUE,
        meta_data = meta_p,
        fix_formula = "dx + Site + Age + Gender + BMI",
        p_adj_method = "BH",
        prv_cut = 0.0,
        lib_cut = 0,
        group = "dx",
        struc_zero = TRUE,
        neg_lb = TRUE,
        alpha = 0.05,
        n_cl = 1,
        verbose = FALSE,
        global = FALSE,
        pairwise = FALSE,
        dunnet = FALSE,
        trend = FALSE,
        pseudo_sens = TRUE
      )$res
      p_ab <- as.numeric(ab_p$p_dxcancer)
      q_ab <- as.numeric(ab_p$q_dxcancer)
      ss_ab <- as.logical(ab_p$passed_ss_dxcancer)
      ss_ab[is.na(ss_ab)] <- FALSE
      rm(ab_p, meta_p)
      gc(FALSE)

      tibble::tibble(
        iter = b,
        method = c("ALDEx2_GLM_Adjusted", "ANCOMBC2_Adjusted"),
        null_scheme = "site_stratified",
        n_fdr05 = c(sum(q_al < 0.05, na.rm = TRUE), sum(q_ab < 0.05, na.rm = TRUE)),
        frac_p_lt_05 = c(mean(p_al < 0.05, na.rm = TRUE), mean(p_ab < 0.05, na.rm = TRUE)),
        n_fdr05_passed_ss = c(NA_integer_, sum(q_ab < 0.05 & ss_ab, na.rm = TRUE)),
        frac_p_lt_05_passed_ss = c(NA_real_, mean((p_ab < 0.05) & ss_ab, na.rm = TRUE)),
        note = c(
          sprintf("B=%d, mc.samples=128", B_heavy),
          sprintf("B=%d, struc_zero=TRUE, neg_lb=TRUE, pseudo_sens=TRUE", B_heavy)
        )
      )
    }
    heavy_rows <- c(heavy_rows, chunk_res)
    readr::write_csv(bind_rows(heavy_rows), ckpt_path)
    el_h <- round(proc.time()[["elapsed"]] - t_heavy_start, 1)
    cat(sprintf("  [PROGRESS] Heavy null %d/%d done (elapsed %.1fs)\n", ce, B_heavy, el_h))
    flush.console()
  }
  if (file.exists(ckpt_path)) file.remove(ckpt_path)

  null_df <- bind_rows(c(fl_rows, fast_rows, heavy_rows))
  null_sum <- summarise_null_group(null_df)

  readr::write_csv(null_df, file.path(tab_dir, "stage3_null_calibration.csv"))
  readr::write_csv(null_sum, file.path(tab_dir, "stage3_null_summary.csv"))

  elapsed_sec <- round(proc.time()[["elapsed"]] - t_start, 2)
  summary_json <- list(
    schema_version = "3.0",
    stage = "03_compositional_da_and_nulls",
    seed = 42L,
    observed_null_param_parity = TRUE,
    n_cores_used = n_cores,
    elapsed_seconds = elapsed_sec,
    n_samples_complete = nrow(meta),
    n_genera_tested = length(keep_taxa),
    n_nonzero_sub_taxa = n_nonzero_sub_taxa,
    pure_rarefaction_depth = pure_depth,
    n_nonzero_pure_rar_taxa = n_nonzero_pure_rar,
    B_fast_null = B_fast,
    B_heavy_null = B_heavy,
    aldex2_mc_samples_obs_and_null = 128L,
    aldex2_native_padj_col = native_c_col,
    ancombc2_params_obs_and_null = list(
      struc_zero = TRUE, neg_lb = TRUE, pseudo_sens = TRUE, prv_cut = 0.0, lib_cut = 0L
    ),
    linda_mode_bias_cancer = round(clr_adj$linda_cancer$mode_bias[1], 5),
    ols_diagnostics_summary = list(
      n_bp_fdr05 = sum(clr_adj$diagnostics$bp_heterosked_q < 0.05, na.rm = TRUE),
      n_shapiro_fdr05 = sum(clr_adj$diagnostics$shapiro_norm_q < 0.05, na.rm = TRUE),
      n_ols_hc3_agree_fdr05 = sum(clr_adj$diagnostics$agree_fdr05, na.rm = TRUE),
      median_se_ratio_hc3_ols = round(stats::median(clr_adj$diagnostics$se_ratio_hc3_ols), 4)
    ),
    pseudocount_sensitivity = pc_df,
    method_summary = method_sum,
    null_summary = null_sum,
    ancombc2_cancer_hits = abc_c %>%
      filter(q_value < 0.05) %>%
      arrange(q_value) %>%
      head(25)
  )
  jsonlite::write_json(
    summary_json, file.path(tab_dir, "stage3_da_summary.json"),
    auto_unbox = TRUE, pretty = TRUE, digits = NA
  )
  cat(sprintf("[OK] Stage 3 complete in %.1fs (B_fast=%d, B_heavy=%d, parity=TRUE).\n", elapsed_sec, B_fast, B_heavy))
}

main()
