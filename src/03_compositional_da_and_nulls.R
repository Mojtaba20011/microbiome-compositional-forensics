# Stage 3: Compositional Differential Abundance Benchmark & Site-Stratified Nulls.
# Evaluates H1 on Baxter GLNE007 Genus counts (>=10% prevalence, n = 488 complete cases).

set.seed(42L)

suppressPackageStartupMessages({
  library(ANCOMBC)
  library(ALDEx2)
  library(phyloseq)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(jsonlite)
})

get_repo_root <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  idx <- which(args == "--repo-root")
  if (length(idx) == 1 && idx < length(args)) {
    return(normalizePath(args[idx + 1], mustWork = TRUE))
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

run_wilcox_tss <- function(rel_mat, dx_vec, case_label, ctrl_label = "normal") {
  idx_case <- which(dx_vec == case_label)
  idx_ctrl <- which(dx_vec == ctrl_label)
  taxa <- colnames(rel_mat)
  pvals <- numeric(length(taxa))
  log2fc <- numeric(length(taxa))
  for (j in seq_along(taxa)) {
    xc <- rel_mat[idx_case, j]
    xn <- rel_mat[idx_ctrl, j]
    if (length(unique(c(xc, xn))) <= 1) {
      pvals[j] <- 1.0
    } else {
      pvals[j] <- suppressWarnings(stats::wilcox.test(xc, xn, exact = FALSE)$p.value)
    }
    log2fc[j] <- log2((mean(xc) + 1e-6) / (mean(xn) + 1e-6))
  }
  qvals <- stats::p.adjust(pvals, method = "BH")
  tibble(taxon = taxa, effect = log2fc, p_value = pvals, q_value = qvals)
}

run_clr_ols <- function(clr_mat, meta_df, adjusted = TRUE) {
  taxa <- colnames(clr_mat)
  n <- length(taxa)
  res_list <- vector("list", 2)
  contrasts <- c("cancer", "adenoma")
  ef_c <- numeric(n); p_c <- numeric(n)
  ef_a <- numeric(n); p_a <- numeric(n)
  for (j in seq_along(taxa)) {
    df_tmp <- meta_df
    df_tmp$y <- clr_mat[, j]
    fit <- if (adjusted) {
      stats::lm(y ~ dx + Site + Age + Gender + BMI, data = df_tmp)
    } else {
      stats::lm(y ~ dx, data = df_tmp)
    }
    sm <- summary(fit)$coefficients
    ef_c[j] <- sm["dxcancer", "Estimate"]
    p_c[j] <- sm["dxcancer", "Pr(>|t|)"]
    ef_a[j] <- sm["dxadenoma", "Estimate"]
    p_a[j] <- sm["dxadenoma", "Pr(>|t|)"]
  }
  list(
    cancer = tibble(taxon = taxa, effect = ef_c, p_value = p_c, q_value = stats::p.adjust(p_c, method = "BH")),
    adenoma = tibble(taxon = taxa, effect = ef_a, p_value = p_a, q_value = stats::p.adjust(p_a, method = "BH"))
  )
}

permute_within_site <- function(dx_vec, site_vec) {
  out <- dx_vec
  for (s in levels(site_vec)) {
    idx <- which(site_vec == s)
    out[idx] <- sample(dx_vec[idx], size = length(idx), replace = FALSE)
  }
  out
}

jaccard_idx <- function(a, b) {
  ua <- unique(a); ub <- unique(b)
  if (length(ua) == 0 && length(ub) == 0) return(1.0)
  length(intersect(ua, ub)) / length(union(ua, ub))
}

main <- function() {
  repo_root <- get_repo_root()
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
  # Align subsampled table to identical taxon universe (filling absent with 0)
  sub_counts <- matrix(0, nrow = nrow(raw_counts), ncol = length(keep_taxa),
                       dimnames = list(ids, keep_taxa))
  common_sub_taxa <- intersect(keep_taxa, colnames(gen_sub_full))
  sub_counts[, common_sub_taxa] <- gen_sub_full[, common_sub_taxa, drop = FALSE]
  n_nonzero_sub_taxa <- sum(colSums(sub_counts) > 0)

  cat(sprintf("[INFO] Baxter DA universe: n=%d complete cases, %d genera (>=10%% prev), %d nonzero in author subsample\n",
              nrow(meta), length(keep_taxa), n_nonzero_sub_taxa))

  # TSS proportions (raw uses FULL raw library size; subsample uses subsample library size)
  rel_raw <- sweep(raw_counts, 1, rowSums(gen_raw_full), "/")
  rel_sub <- sweep(sub_counts, 1, rowSums(gen_sub_full), "/")
  clr_raw <- clr_matrix(raw_counts, pseudocount = 0.5)

  # 1. TSS Wilcoxon Naive
  tss_c <- run_wilcox_tss(rel_raw, meta$dx, "cancer") %>% mutate(method = "TSS_Wilcoxon_Naive", contrast = "cancer_vs_normal", passed_ss = NA)
  tss_a <- run_wilcox_tss(rel_raw, meta$dx, "adenoma") %>% mutate(method = "TSS_Wilcoxon_Naive", contrast = "adenoma_vs_normal", passed_ss = NA)

  # 2. Rarefied Wilcoxon (author subsampled)
  rar_c <- run_wilcox_tss(rel_sub, meta$dx, "cancer") %>% mutate(method = "Rarefied_Wilcoxon", contrast = "cancer_vs_normal", passed_ss = NA)
  rar_a <- run_wilcox_tss(rel_sub, meta$dx, "adenoma") %>% mutate(method = "Rarefied_Wilcoxon", contrast = "adenoma_vs_normal", passed_ss = NA)

  # 3 & 4. CLR OLS Unadjusted / Adjusted
  clr_u <- run_clr_ols(clr_raw, meta, adjusted = FALSE)
  clr_adj <- run_clr_ols(clr_raw, meta, adjusted = TRUE)
  clru_c <- clr_u$cancer %>% mutate(method = "CLR_OLS_Unadjusted", contrast = "cancer_vs_normal", passed_ss = NA)
  clru_a <- clr_u$adenoma %>% mutate(method = "CLR_OLS_Unadjusted", contrast = "adenoma_vs_normal", passed_ss = NA)
  clra_c <- clr_adj$cancer %>% mutate(method = "CLR_OLS_Adjusted", contrast = "cancer_vs_normal", passed_ss = NA)
  clra_a <- clr_adj$adenoma %>% mutate(method = "CLR_OLS_Adjusted", contrast = "adenoma_vs_normal", passed_ss = NA)

  # 5. ALDEx2 GLM Adjusted
  cat("[RUN] ALDEx2::aldex.glm (mc.samples = 128)...\n")
  set.seed(42L)
  mm <- stats::model.matrix(~ dx + Site + Age + Gender + BMI, data = meta)
  x_aldex <- ALDEx2::aldex.clr(t(raw_counts), mm, mc.samples = 128, denom = "all", verbose = FALSE)
  aldex_res <- ALDEx2::aldex.glm(x_aldex)
  aldex_cols <- colnames(aldex_res)
  cat("[INFO] ALDEx2 cancer cols:", paste(grep("dxcancer", aldex_cols, value = TRUE), collapse = ", "), "\n")
  aldex_c <- tibble(
    taxon = rownames(aldex_res),
    effect = as.numeric(aldex_res[["dxcancer:Est"]]),
    p_value = as.numeric(aldex_res[["dxcancer:pval"]]),
    q_value = stats::p.adjust(as.numeric(aldex_res[["dxcancer:pval"]]), method = "BH"),
    method = "ALDEx2_GLM_Adjusted",
    contrast = "cancer_vs_normal",
    passed_ss = NA
  )
  aldex_a <- tibble(
    taxon = rownames(aldex_res),
    effect = as.numeric(aldex_res[["dxadenoma:Est"]]),
    p_value = as.numeric(aldex_res[["dxadenoma:pval"]]),
    q_value = stats::p.adjust(as.numeric(aldex_res[["dxadenoma:pval"]]), method = "BH"),
    method = "ALDEx2_GLM_Adjusted",
    contrast = "adenoma_vs_normal",
    passed_ss = NA
  )

  # 6. ANCOM-BC2 Adjusted (with pseudo_sens = TRUE)
  # Pass plain integer matrix + meta_data directly (no optional 'microbiome' wrapper needed).
  cat("[RUN] ANCOMBC::ancombc2 (pseudo_sens = TRUE)...\n")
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
  cat("[INFO] ANCOM-BC2 cols:", paste(colnames(abc_res), collapse = ", "), "\n")
  readr::write_csv(abc_res, file.path(tab_dir, "stage3_ancombc2_results.csv"))

  abc_c <- tibble(
    taxon = abc_res$taxon,
    effect = as.numeric(abc_res$lfc_dxcancer),
    p_value = as.numeric(abc_res$p_dxcancer),
    q_value = as.numeric(abc_res$q_dxcancer),
    method = "ANCOMBC2_Adjusted",
    contrast = "cancer_vs_normal",
    passed_ss = as.logical(abc_res$passed_ss_dxcancer)
  )
  abc_a <- tibble(
    taxon = abc_res$taxon,
    effect = as.numeric(abc_res$lfc_dxadenoma),
    p_value = as.numeric(abc_res$p_dxadenoma),
    q_value = as.numeric(abc_res$q_dxadenoma),
    method = "ANCOMBC2_Adjusted",
    contrast = "adenoma_vs_normal",
    passed_ss = as.logical(abc_res$passed_ss_dxadenoma)
  )

  all_da <- bind_rows(
    tss_c, tss_a, rar_c, rar_a, clru_c, clru_a, clra_c, clra_a, aldex_c, aldex_a, abc_c, abc_a
  )
  readr::write_csv(all_da, file.path(tab_dir, "stage3_da_all_methods.csv"))

  # Method summary table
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

  # Jaccard overlap & Spearman rho (cancer_vs_normal)
  sig_sets <- list(
    TSS_Wilcoxon_Naive = tss_c$taxon[tss_c$q_value < 0.05],
    Rarefied_Wilcoxon = rar_c$taxon[rar_c$q_value < 0.05],
    CLR_OLS_Unadjusted = clru_c$taxon[clru_c$q_value < 0.05],
    CLR_OLS_Adjusted = clra_c$taxon[clra_c$q_value < 0.05],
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
  jdf <- as_tibble(jmat, rownames = "method")
  readr::write_csv(jdf, file.path(tab_dir, "stage3_da_jaccard_matrix.csv"))

  # Effect-size Spearman correlation vs ANCOMBC2_Adjusted
  eff_df <- tibble(
    taxon = keep_taxa,
    TSS_Wilcoxon = tss_c$effect[match(keep_taxa, tss_c$taxon)],
    Rarefied_Wilcoxon = rar_c$effect[match(keep_taxa, rar_c$taxon)],
    CLR_OLS_Unadj = clru_c$effect[match(keep_taxa, clru_c$taxon)],
    CLR_OLS_Adj = clra_c$effect[match(keep_taxa, clra_c$taxon)],
    ALDEx2_Adj = aldex_c$effect[match(keep_taxa, aldex_c$taxon)],
    ANCOMBC2_Adj = abc_c$effect[match(keep_taxa, abc_c$taxon)]
  )
  rho_mat <- round(stats::cor(eff_df[, -1], method = "spearman", use = "pairwise.complete.obs"), 4)
  readr::write_csv(as_tibble(rho_mat, rownames = "method"), file.path(tab_dir, "stage3_da_effect_spearman.csv"))

  # Site-stratified Permutation Null Calibration (dx shuffled within Site)
  B_fast <- 50L
  B_heavy <- 20L
  null_rows <- list()

  cat(sprintf("[RUN] Fast null calibration (B=%d, Site-stratified)...\n", B_fast))
  set.seed(42L)
  for (b in seq_len(B_fast)) {
    meta_p <- meta
    meta_p$dx <- permute_within_site(meta$dx, meta$Site)
    r_tss <- run_wilcox_tss(rel_raw, meta_p$dx, "cancer")
    r_rar <- run_wilcox_tss(rel_sub, meta_p$dx, "cancer")
    r_clru <- run_clr_ols(clr_raw, meta_p, adjusted = FALSE)$cancer
    r_clra <- run_clr_ols(clr_raw, meta_p, adjusted = TRUE)$cancer
    null_rows[[length(null_rows) + 1L]] <- tibble(
      iter = b,
      method = c("TSS_Wilcoxon_Naive", "Rarefied_Wilcoxon", "CLR_OLS_Unadjusted", "CLR_OLS_Adjusted"),
      n_fdr05 = c(sum(r_tss$q_value < 0.05), sum(r_rar$q_value < 0.05),
                  sum(r_clru$q_value < 0.05), sum(r_clra$q_value < 0.05)),
      frac_p_lt_05 = c(mean(r_tss$p_value < 0.05), mean(r_rar$p_value < 0.05),
                       mean(r_clru$p_value < 0.05), mean(r_clra$p_value < 0.05)),
      n_fdr05_passed_ss = NA_integer_,
      note = "B=50"
    )
  }

  cat(sprintf("[RUN] Heavy null calibration: ANCOM-BC2 & ALDEx2 (B=%d, Site-stratified)...\n", B_heavy))
  set.seed(142L)
  for (b in seq_len(B_heavy)) {
    meta_p <- meta
    meta_p$dx <- permute_within_site(meta$dx, meta$Site)

    # ALDEx2 null (mc.samples = 64 for runtime)
    mm_p <- stats::model.matrix(~ dx + Site + Age + Gender + BMI, data = meta_p)
    xp <- ALDEx2::aldex.clr(t(raw_counts), mm_p, mc.samples = 64, denom = "all", verbose = FALSE)
    rp <- ALDEx2::aldex.glm(xp)
    p_al <- as.numeric(rp[["dxcancer:pval"]])
    q_al <- stats::p.adjust(p_al, method = "BH")

    # ANCOM-BC2 null (pseudo_sens = TRUE, struc_zero = FALSE for speed)
    ab_p <- ANCOMBC::ancombc2(
      data = t(raw_counts),
      taxa_are_rows = TRUE,
      meta_data = meta_p,
      fix_formula = "dx + Site + Age + Gender + BMI",
      p_adj_method = "BH",
      prv_cut = 0.0,
      lib_cut = 0,
      group = "dx",
      struc_zero = FALSE,
      neg_lb = FALSE,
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

    null_rows[[length(null_rows) + 1L]] <- tibble(
      iter = b,
      method = c("ALDEx2_GLM_Adjusted", "ANCOMBC2_Adjusted"),
      n_fdr05 = c(sum(q_al < 0.05, na.rm = TRUE), sum(q_ab < 0.05, na.rm = TRUE)),
      frac_p_lt_05 = c(mean(p_al < 0.05, na.rm = TRUE), mean(p_ab < 0.05, na.rm = TRUE)),
      n_fdr05_passed_ss = c(NA_integer_, sum(q_ab < 0.05 & ss_ab, na.rm = TRUE)),
      note = c("B=20, mc.samples=64", "B=20, struc_zero=FALSE, pseudo_sens=TRUE")
    )
    if (b %% 5 == 0) cat(sprintf("  -> Heavy null %d/%d done\n", b, B_heavy))
  }

  null_df <- bind_rows(null_rows)
  null_sum <- null_df %>%
    group_by(method, note) %>%
    summarise(
      B = n(),
      median_fdr05 = stats::median(n_fdr05),
      mean_fdr05 = round(mean(n_fdr05), 2),
      max_fdr05 = max(n_fdr05),
      median_fdr05_passed_ss = if (all(is.na(n_fdr05_passed_ss))) NA_real_ else stats::median(n_fdr05_passed_ss),
      mean_fpr_p05 = round(mean(frac_p_lt_05), 4),
      .groups = "drop"
    )

  readr::write_csv(null_df, file.path(tab_dir, "stage3_null_calibration.csv"))
  readr::write_csv(null_sum, file.path(tab_dir, "stage3_null_summary.csv"))

  summary_json <- list(
    schema_version = "3.0",
    stage = "03_compositional_da_and_nulls",
    seed = 42L,
    n_samples_complete = nrow(meta),
    n_genera_tested = length(keep_taxa),
    n_nonzero_sub_taxa = n_nonzero_sub_taxa,
    B_fast_null = B_fast,
    B_heavy_null = B_heavy,
    method_summary = method_sum,
    null_summary = null_sum,
    ancombc2_cancer_hits = abc_c %>%
      filter(q_value < 0.05) %>%
      arrange(q_value) %>%
      head(25)
  )
  jsonlite::write_json(summary_json, file.path(tab_dir, "stage3_da_summary.json"),
                       auto_unbox = TRUE, pretty = TRUE, digits = NA)
  cat("[OK] Stage 3 compositional DA & permutation nulls complete.\n")
}

main()
