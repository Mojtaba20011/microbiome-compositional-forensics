# Stage 5b: Counterfactual Perturbation Battery (P1-P5) on Union CRC Candidate Genera.
# Upgrades (v2.0.0):
#   - ANCOM-BC2 LOSO folds run with identical Stage 3 parameters (struc_zero=TRUE, neg_lb=TRUE, pseudo_sens=TRUE)
#     and track passed_ss explicitly (fixing false 4/4 scores for rejected taxa).
#   - Compares 5-tier ordinal linear trend (0..4) against categorical 5-level Dx_Bin model + nested F-test.
#   - Renames OTU replication -> OTU-level Concordance (otu_concordant_q05).

set.seed(42L)

suppressPackageStartupMessages({
  library(ANCOMBC)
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

fit_clr_ols_cancer <- function(clr_mat, meta_df, formula_str, term_name, taxa_subset, label) {
  taxa <- intersect(taxa_subset, colnames(clr_mat))
  n_all <- colnames(clr_mat)
  p_all <- numeric(length(n_all))
  ef_all <- numeric(length(n_all))
  names(p_all) <- n_all
  names(ef_all) <- n_all
  f_obj <- stats::as.formula(paste("y ~", formula_str))
  for (j in seq_along(n_all)) {
    df_tmp <- meta_df
    df_tmp$y <- clr_mat[, j]
    fit <- stats::lm(f_obj, data = df_tmp)
    sm <- summary(fit)$coefficients
    if (term_name %in% rownames(sm)) {
      ef_all[j] <- sm[term_name, "Estimate"]
      p_all[j] <- sm[term_name, "Pr(>|t|)"]
    } else {
      ef_all[j] <- NA_real_
      p_all[j] <- NA_real_
    }
  }
  q_all <- stats::p.adjust(p_all, method = "BH")
  tibble(
    perturbation = label,
    n_samples = nrow(meta_df),
    n_universe = length(n_all),
    taxon = taxa,
    effect = as.numeric(ef_all[taxa]),
    p_value = as.numeric(p_all[taxa]),
    q_value = as.numeric(q_all[taxa]),
    passed_ss = NA
  )
}

main <- function() {
  repo_root <- get_repo_root()
  proc_dir <- file.path(repo_root, "data", "processed")
  tab_dir <- file.path(repo_root, "results", "tables")
  dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

  # Load union of cancer_vs_normal FDR<0.05 candidate genera from original 6 core methods
  # (keeps stable 18-genus audit panel while also evaluating new methods if present)
  da <- readr::read_csv(file.path(tab_dir, "stage3_da_all_methods.csv"), show_col_types = FALSE)
  c_da <- da %>% filter(contrast == "cancer_vs_normal")
  core_6 <- c(
    "TSS_Wilcoxon_Naive", "Rarefied_Wilcoxon", "CLR_OLS_Unadjusted",
    "CLR_OLS_Adjusted", "ALDEx2_GLM_Adjusted", "ANCOMBC2_Adjusted"
  )
  cand_genera <- sort(unique(c_da$taxon[c_da$method %in% core_6 & c_da$q_value < 0.05]))
  cat(sprintf("[INFO] Auditing %d union CRC candidate genera across P1-P5.\n", length(cand_genera)))

  ref_signs <- c_da %>%
    filter(method == "CLR_OLS_Adjusted", taxon %in% cand_genera) %>%
    select(taxon, ref_effect = effect)

  meta_raw <- readr::read_tsv(file.path(proc_dir, "baxter_metadata_clean.tsv"), show_col_types = FALSE) %>%
    mutate(
      sample_id = as.character(sample_id),
      dx = factor(dx, levels = c("normal", "adenoma", "cancer")),
      Site = factor(Site),
      Gender = factor(Gender),
      Dx_Bin = as.character(Dx_Bin)
    ) %>%
    as.data.frame()
  rownames(meta_raw) <- meta_raw$sample_id

  load_mat <- function(fname, ids) {
    df <- readr::read_tsv(file.path(proc_dir, fname), show_col_types = FALSE) %>%
      mutate(sample_id = as.character(sample_id))
    mat <- as.matrix(df[, -1, drop = FALSE])
    rownames(mat) <- df$sample_id
    mat[ids, , drop = FALSE]
  }

  gen_all <- load_mat("baxter_genus_counts.tsv", meta_raw$sample_id)
  otu_all <- load_mat("baxter_otu_counts.tsv", meta_raw$sample_id)
  otu_map <- readr::read_tsv(file.path(proc_dir, "baxter_otu_to_genus_map.tsv"), show_col_types = FALSE)

  meta_cc <- meta_raw %>% filter(complete_covariates == 1)
  ids_cc <- meta_cc$sample_id
  gen_cc <- gen_all[ids_cc, , drop = FALSE]
  keep10 <- colnames(gen_cc)[colMeans(gen_cc > 0) >= 0.10]
  clr10_cc <- clr_matrix(gen_cc[, keep10, drop = FALSE], 0.5)

  rows <- list()

  rows[["ref_CLR_OLS_Adj"]] <- fit_clr_ols_cancer(
    clr10_cc, meta_cc, "dx + Site + Age + Gender + BMI", "dxcancer", cand_genera, "ref_CLR_OLS_Adj"
  )

  # P1: Unadjusted + 4x Leave-One-Site-Out (CLR OLS + ANCOM-BC2 with full Stage 3 parity!)
  cat("[RUN] P1: Unadjusted + 4x LOSO (ANCOM-BC2 struc_zero=TRUE, neg_lb=TRUE, pseudo_sens=TRUE)...\n")
  rows[["P1_unadjusted"]] <- fit_clr_ols_cancer(
    clr10_cc, meta_cc, "dx", "dxcancer", cand_genera, "P1_unadjusted"
  )
  sites <- levels(meta_cc$Site)
  loso_ancom_rows <- list()
  for (s in sites) {
    s_tag <- gsub(" ", "", s)
    sub_idx <- which(meta_cc$Site != s)
    m_sub <- meta_cc[sub_idx, , drop = FALSE]
    m_sub$Site <- droplevels(m_sub$Site)
    lbl <- paste0("P1_loso_drop_", s_tag)
    rows[[lbl]] <- fit_clr_ols_cancer(
      clr10_cc[sub_idx, , drop = FALSE], m_sub, "dx + Site + Age + Gender + BMI", "dxcancer", cand_genera, lbl
    )

    set.seed(42L)
    abc_s <- ANCOMBC::ancombc2(
      data = t(gen_cc[sub_idx, keep10, drop = FALSE]),
      taxa_are_rows = TRUE,
      meta_data = m_sub,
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
    loso_ancom_rows[[lbl]] <- abc_s %>%
      filter(taxon %in% cand_genera) %>%
      transmute(
        perturbation = paste0("P1_ancombc2_loso_drop_", s_tag),
        n_samples = nrow(m_sub),
        n_universe = nrow(abc_s),
        taxon = as.character(taxon),
        effect = as.numeric(lfc_dxcancer),
        p_value = as.numeric(p_dxcancer),
        q_value = as.numeric(q_dxcancer),
        passed_ss = as.logical(passed_ss_dxcancer)
      )
  }
  for (nm in names(loso_ancom_rows)) rows[[paste0("ancom_", nm)]] <- loso_ancom_rows[[nm]]

  # P2: Clinical & QC exclusions
  cat("[RUN] P2: Clinical & QC exclusions...\n")
  idx_abx <- which(meta_cc$Abx == 0)
  rows[["P2_excl_Abx"]] <- fit_clr_ols_cancer(
    clr10_cc[idx_abx, , drop = FALSE], meta_cc[idx_abx, , drop = FALSE],
    "dx + Site + Age + Gender + BMI", "dxcancer", cand_genera, "P2_excl_Abx"
  )
  idx_lc <- which(meta_cc$qc_low_complexity == 0)
  rows[["P2_excl_low_complexity"]] <- fit_clr_ols_cancer(
    clr10_cc[idx_lc, , drop = FALSE], meta_cc[idx_lc, , drop = FALSE],
    "dx + Site + Age + Gender + BMI", "dxcancer", cand_genera, "P2_excl_low_complexity"
  )
  clr10_all <- clr_matrix(gen_all[, colnames(gen_all)[colMeans(gen_all > 0) >= 0.10], drop = FALSE], 0.5)
  rows[["P2_all_490_noBMI"]] <- fit_clr_ols_cancer(
    clr10_all, meta_raw, "dx + Site + Age + Gender", "dxcancer", cand_genera, "P2_all_490_noBMI"
  )

  # P3: Normal subtype granularity
  cat("[RUN] P3: Normal subtype granularity...\n")
  idx_sn <- which(meta_cc$Dx_Bin != "High Risk Normal")
  rows[["P3_strict_Normal_only"]] <- fit_clr_ols_cancer(
    clr10_cc[idx_sn, , drop = FALSE], meta_cc[idx_sn, , drop = FALSE],
    "dx + Site + Age + Gender + BMI", "dxcancer", cand_genera, "P3_strict_Normal_only"
  )
  idx_hrn <- which(meta_cc$Dx_Bin %in% c("Normal", "High Risk Normal"))
  m_hrn <- meta_cc[idx_hrn, , drop = FALSE]
  m_hrn$hrn <- factor(m_hrn$Dx_Bin, levels = c("Normal", "High Risk Normal"))
  hrn_all <- fit_clr_ols_cancer(
    clr10_cc[idx_hrn, , drop = FALSE], m_hrn,
    "hrn + Site + Age + Gender + BMI", "hrnHigh Risk Normal", keep10, "P3_HRNormal_vs_Normal"
  )
  n_hrn_fdr05 <- sum(hrn_all$q_value < 0.05, na.rm = TRUE)
  n_hrn_p05 <- sum(hrn_all$p_value < 0.05, na.rm = TRUE)

  # P4: 5-tier Ordinal linear trend vs Categorical 5-level Dx_Bin + nested non-linearity F-test
  cat("[RUN] P4: Ordinal (0..4) vs Categorical 5-tier Dx_Bin & non-linearity F-test...\n")
  dx_levels <- c("Normal", "High Risk Normal", "Adenoma", "adv Adenoma", "Cancer")
  ord_map <- c("Normal" = 0, "High Risk Normal" = 1, "Adenoma" = 2, "adv Adenoma" = 3, "Cancer" = 4)
  m_ord <- meta_cc
  m_ord$dx_ord <- as.numeric(ord_map[m_ord$Dx_Bin])
  m_ord$dx_cat <- factor(m_ord$Dx_Bin, levels = dx_levels)
  rows[["P4_ordinal_DxBin"]] <- fit_clr_ols_cancer(
    clr10_cc, m_ord, "dx_ord + Site + Age + Gender + BMI", "dx_ord", cand_genera, "P4_ordinal_DxBin"
  )
  rows[["P4_categorical_DxBin_Cancer"]] <- fit_clr_ols_cancer(
    clr10_cc, m_ord, "dx_cat + Site + Age + Gender + BMI", "dx_catCancer", cand_genera, "P4_categorical_DxBin_Cancer"
  )

  # Nested ANOVA non-linearity test across all 115 genera for clean BH adjustment
  ord_p_all <- numeric(length(keep10)); names(ord_p_all) <- keep10
  nonlin_F_all <- numeric(length(keep10)); names(nonlin_F_all) <- keep10
  nonlin_p_all <- numeric(length(keep10)); names(nonlin_p_all) <- keep10
  est_hrn <- numeric(length(keep10)); est_ade <- numeric(length(keep10))
  est_aade <- numeric(length(keep10)); est_ca <- numeric(length(keep10))
  p_ca_cat <- numeric(length(keep10)); names(p_ca_cat) <- keep10
  ord_est <- numeric(length(keep10))

  for (j in seq_along(keep10)) {
    df_tmp <- m_ord
    df_tmp$y <- clr10_cc[, j]
    fit_o <- stats::lm(y ~ dx_ord + Site + Age + Gender + BMI, data = df_tmp)
    fit_c <- stats::lm(y ~ dx_cat + Site + Age + Gender + BMI, data = df_tmp)
    sm_o <- summary(fit_o)$coefficients
    sm_c <- summary(fit_c)$coefficients
    an <- stats::anova(fit_o, fit_c)
    ord_est[j] <- sm_o["dx_ord", "Estimate"]
    ord_p_all[j] <- sm_o["dx_ord", "Pr(>|t|)"]
    est_hrn[j] <- sm_c["dx_catHigh Risk Normal", "Estimate"]
    est_ade[j] <- sm_c["dx_catAdenoma", "Estimate"]
    est_aade[j] <- sm_c["dx_catadv Adenoma", "Estimate"]
    est_ca[j] <- sm_c["dx_catCancer", "Estimate"]
    p_ca_cat[j] <- sm_c["dx_catCancer", "Pr(>|t|)"]
    nonlin_F_all[j] <- as.numeric(an$F[2])
    nonlin_p_all[j] <- as.numeric(an$`Pr(>F)`[2])
  }
  dxbin_comp_all <- tibble(
    taxon = keep10,
    ordinal_slope = ord_est,
    ordinal_p = ord_p_all,
    ordinal_q = stats::p.adjust(ord_p_all, method = "BH"),
    est_HighRiskNormal = est_hrn,
    est_Adenoma = est_ade,
    est_advAdenoma = est_aade,
    est_Cancer = est_ca,
    cat_cancer_p = p_ca_cat,
    cat_cancer_q = stats::p.adjust(p_ca_cat, method = "BH"),
    nonlinearity_F = nonlin_F_all,
    nonlinearity_p = nonlin_p_all,
    nonlinearity_q = stats::p.adjust(nonlin_p_all, method = "BH")
  )
  dxbin_comp <- dxbin_comp_all %>% filter(taxon %in% cand_genera) %>% arrange(cat_cancer_q)
  readr::write_csv(dxbin_comp, file.path(tab_dir, "stage5_dxbin_categorical_vs_ordinal.csv"))

  idx_ca <- which(meta_cc$dx == "cancer")
  fit_ca <- as.numeric(meta_cc$fit_result[idx_ca])
  fit_rows <- list()
  for (g in cand_genera) {
    ct <- suppressWarnings(stats::cor.test(clr10_cc[idx_ca, g], fit_ca, method = "spearman", exact = FALSE))
    fit_rows[[g]] <- tibble(
      taxon = g,
      n_cancer = length(idx_ca),
      spearman_rho = as.numeric(ct$estimate),
      p_value = as.numeric(ct$p.value)
    )
  }
  fit_df <- bind_rows(fit_rows) %>%
    mutate(q_value = stats::p.adjust(p_value, method = "BH"))

  # P5: Prevalence sensitivity (5% & 20%) + OTU-level Concordance
  cat("[RUN] P5: Prevalence thresholds (5% & 20%) & OTU-level Concordance...\n")
  keep05 <- colnames(gen_cc)[colMeans(gen_cc > 0) >= 0.05]
  keep20 <- colnames(gen_cc)[colMeans(gen_cc > 0) >= 0.20]
  clr05_cc <- clr_matrix(gen_cc[, keep05, drop = FALSE], 0.5)
  clr20_cc <- clr_matrix(gen_cc[, keep20, drop = FALSE], 0.5)
  rows[["P5_prev05"]] <- fit_clr_ols_cancer(
    clr05_cc, meta_cc, "dx + Site + Age + Gender + BMI", "dxcancer", cand_genera, "P5_prev05"
  )
  rows[["P5_prev20"]] <- fit_clr_ols_cancer(
    clr20_cc, meta_cc, "dx + Site + Age + Gender + BMI", "dxcancer", cand_genera, "P5_prev20"
  )

  otu_cc <- otu_all[ids_cc, , drop = FALSE]
  keep_otu10 <- colnames(otu_cc)[colMeans(otu_cc > 0) >= 0.10]
  clr_otu10 <- clr_matrix(otu_cc[, keep_otu10, drop = FALSE], 0.5)
  otu_res_all <- fit_clr_ols_cancer(
    clr_otu10, meta_cc, "dx + Site + Age + Gender + BMI", "dxcancer", keep_otu10, "P5_otu_prev10"
  ) %>%
    left_join(otu_map %>% select(otu_id, genus_clean), by = c("taxon" = "otu_id"))

  otu_conc_rows <- vector("list", length(cand_genera))
  for (i in seq_along(cand_genera)) {
    g <- cand_genera[i]
    ref_ef <- ref_signs$ref_effect[match(g, ref_signs$taxon)]
    sub <- otu_res_all[!is.na(otu_res_all$genus_clean) & otu_res_all$genus_clean == g, , drop = FALSE]
    if (nrow(sub) == 0 || all(is.na(sub$p_value))) {
      otu_conc_rows[[i]] <- tibble(
        taxon = g, ref_effect = ref_ef, n_otus_tested = nrow(sub),
        best_otu_id = NA_character_, best_otu_effect = NA_real_,
        best_otu_p = NA_real_, best_otu_q = NA_real_,
        same_sign = FALSE, otu_concordant_q05 = FALSE
      )
    } else {
      idx_min <- which.min(sub$p_value)
      b_ef <- as.numeric(sub$effect[idx_min])
      b_p <- as.numeric(sub$p_value[idx_min])
      b_q <- as.numeric(sub$q_value[idx_min])
      s_ok <- isTRUE(sign(b_ef) == sign(ref_ef))
      otu_conc_rows[[i]] <- tibble(
        taxon = g, ref_effect = ref_ef, n_otus_tested = nrow(sub),
        best_otu_id = as.character(sub$taxon[idx_min]),
        best_otu_effect = b_ef, best_otu_p = b_p, best_otu_q = b_q,
        same_sign = s_ok, otu_concordant_q05 = isTRUE((b_q < 0.05) && s_ok)
      )
    }
  }
  otu_conc <- bind_rows(otu_conc_rows)

  pert_df <- bind_rows(rows) %>%
    left_join(ref_signs, by = "taxon") %>%
    mutate(
      same_sign = sign(effect) == sign(ref_effect),
      pass_p05 = (p_value < 0.05) & same_sign,
      pass_q05 = (q_value < 0.05) & same_sign,
      pass_q05_ss = ifelse(is.na(passed_ss), NA, (q_value < 0.05) & passed_ss & same_sign)
    )

  readr::write_csv(pert_df, file.path(tab_dir, "stage5_perturbation_matrix.csv"))
  readr::write_csv(fit_df, file.path(tab_dir, "stage5_cancer_fit_spearman.csv"))
  readr::write_csv(otu_conc, file.path(tab_dir, "stage5_otu_concordance.csv"))

  summary_obj <- list(
    schema_version = "3.0",
    stage = "05b_perturbation_battery",
    seed = 42L,
    n_candidates = length(cand_genera),
    n_complete_cases = nrow(meta_cc),
    n_genera_prev05 = length(keep05),
    n_genera_prev10 = length(keep10),
    n_genera_prev20 = length(keep20),
    n_otus_prev10 = length(keep_otu10),
    p3_hrnormal_vs_normal = list(
      n_samples = nrow(m_hrn),
      n_normal = sum(m_hrn$Dx_Bin == "Normal"),
      n_hr_normal = sum(m_hrn$Dx_Bin == "High Risk Normal"),
      n_genera_p05 = n_hrn_p05,
      n_genera_fdr05 = n_hrn_fdr05
    ),
    p4_nonlinearity_summary = list(
      n_candidates_nonlin_p05 = sum(dxbin_comp$nonlinearity_p < 0.05, na.rm = TRUE),
      n_candidates_nonlin_q05 = sum(dxbin_comp$nonlinearity_q < 0.05, na.rm = TRUE)
    ),
    p4_cancer_fit_spearman = fit_df,
    p5_otu_concordance = otu_conc
  )
  jsonlite::write_json(
    summary_obj,
    file.path(tab_dir, "stage5_perturbation_summary.json"),
    auto_unbox = TRUE, pretty = TRUE, digits = NA
  )
  cat(sprintf(
    "[OK] Stage 5b complete (%d rows, HRN vs Normal FDR<0.05: %d, non-linear Dx_Bin p<0.05: %d/%d).\n",
    nrow(pert_df), n_hrn_fdr05,
    sum(dxbin_comp$nonlinearity_p < 0.05, na.rm = TRUE), nrow(dxbin_comp)
  ))
}

main()
