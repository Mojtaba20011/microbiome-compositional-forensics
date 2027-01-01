# Stage 2: Beta-Diversity, Multi-Center Confounding & Dispersion (PERMANOVA + betadisper).
# Evaluates H2 across 5 distance matrices on Baxter GLNE007 complete cases (n = 488).
# Primary pre-specified distance: Aitchison_Genus. Other 4 are sensitivity distances.

set.seed(42L)

suppressPackageStartupMessages({
  library(vegan)
  library(permute)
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

tss_matrix <- function(counts_mat) {
  rs <- rowSums(counts_mat)
  sweep(counts_mat, 1, rs, "/")
}

lookup_pair <- function(vec, a, b) {
  k1 <- paste0(a, "-", b)
  k2 <- paste0(b, "-", a)
  if (k1 %in% names(vec)) {
    return(as.numeric(vec[[k1]]))
  }
  if (k2 %in% names(vec)) {
    return(as.numeric(vec[[k2]]))
  }
  stop(sprintf(
    "Pairwise key for (%s, %s) not found. Available keys: %s",
    a, b, paste(names(vec), collapse = ", ")
  ))
}

run_one_distance <- function(label, dmat, meta, perms = 999L, is_primary = FALSE) {
  set.seed(42L)
  ad_unadj <- vegan::adonis2(dmat ~ dx, data = meta, permutations = perms)

  set.seed(42L)
  ad_marg <- vegan::adonis2(
    dmat ~ dx + Site + Age + Gender + BMI,
    data = meta, permutations = perms, by = "margin"
  )

  # Covariate-adjusted PERMANOVA with permutations restricted within Site blocks
  ctrl_blocks <- permute::how(blocks = meta$Site, nperm = perms)
  set.seed(42L)
  ad_blocks_adj <- vegan::adonis2(
    dmat ~ dx + Age + Gender + BMI,
    data = meta, permutations = ctrl_blocks, by = "margin"
  )

  set.seed(42L)
  ad_strata <- vegan::adonis2(
    dmat ~ dx,
    data = meta, permutations = permute::how(blocks = meta$Site, nperm = perms)
  )

  extract_adonis <- function(obj, model_name) {
    tbl_raw <- as.data.frame(unclass(obj), check.names = FALSE, stringsAsFactors = FALSE)
    tbl_raw$term <- rownames(obj)
    tbl_raw <- tbl_raw[!(tbl_raw$term %in% c("Residual", "Total")), , drop = FALSE]
    tibble(
      distance = label,
      is_primary = is_primary,
      model = model_name,
      term = as.character(tbl_raw[["term"]]),
      df = as.integer(tbl_raw[["Df"]]),
      sum_of_sqs = as.numeric(tbl_raw[["SumOfSqs"]]),
      R2 = as.numeric(tbl_raw[["R2"]]),
      F_stat = as.numeric(tbl_raw[["F"]]),
      p_value = as.numeric(tbl_raw[["Pr(>F)"]]),
      permutations = as.integer(perms)
    )
  }

  perm_tbl <- bind_rows(
    extract_adonis(ad_unadj, "unadjusted_dx"),
    extract_adonis(ad_marg, "adjusted_margin"),
    extract_adonis(ad_blocks_adj, "adjusted_blocks_site"),
    extract_adonis(ad_strata, "strata_site_dx")
  )

  # betadisper on dx (with order-invariant pairwise lookup) and Site
  set.seed(42L)
  bd_dx <- vegan::betadisper(dmat, group = meta$dx)
  set.seed(42L)
  pt_dx <- vegan::permutest(bd_dx, pairwise = TRUE, permutations = perms)

  set.seed(42L)
  bd_site <- vegan::betadisper(dmat, group = meta$Site)
  set.seed(42L)
  pt_site <- vegan::permutest(bd_site, permutations = perms)

  grp_means <- tapply(bd_dx$distances, meta$dx, mean)
  grp_meds <- tapply(bd_dx$distances, meta$dx, median)
  pw_perm <- pt_dx$pairwise$permuted

  bd_row <- tibble(
    distance = label,
    is_primary = is_primary,
    dx_F = as.numeric(pt_dx$tab$F[1]),
    dx_p = as.numeric(pt_dx$tab$`Pr(>F)`[1]),
    mean_dist_normal = as.numeric(grp_means["normal"]),
    mean_dist_adenoma = as.numeric(grp_means["adenoma"]),
    mean_dist_cancer = as.numeric(grp_means["cancer"]),
    median_dist_normal = as.numeric(grp_meds["normal"]),
    median_dist_adenoma = as.numeric(grp_meds["adenoma"]),
    median_dist_cancer = as.numeric(grp_meds["cancer"]),
    pw_adenoma_normal_p = lookup_pair(pw_perm, "normal", "adenoma"),
    pw_cancer_normal_p = lookup_pair(pw_perm, "normal", "cancer"),
    pw_cancer_adenoma_p = lookup_pair(pw_perm, "adenoma", "cancer"),
    site_F = as.numeric(pt_site$tab$F[1]),
    site_p = as.numeric(pt_site$tab$`Pr(>F)`[1]),
    permutations = as.integer(perms)
  )

  # Within-site betadisper sensitivity across each clinical center
  dmat_full <- as.matrix(dmat)
  ws_rows <- list()
  for (s in levels(meta$Site)) {
    idx_s <- which(meta$Site == s)
    sub_dx <- droplevels(meta$dx[idx_s])
    sub_d <- stats::as.dist(dmat_full[idx_s, idx_s, drop = FALSE])
    set.seed(42L)
    bd_s <- vegan::betadisper(sub_d, group = sub_dx)
    set.seed(42L)
    pt_s <- vegan::permutest(bd_s, permutations = perms)
    m_s <- tapply(bd_s$distances, sub_dx, mean)
    ws_rows[[s]] <- tibble(
      distance = label,
      Site = s,
      n_samples = length(idx_s),
      n_normal = sum(sub_dx == "normal"),
      n_adenoma = sum(sub_dx == "adenoma"),
      n_cancer = sum(sub_dx == "cancer"),
      dx_F = as.numeric(pt_s$tab$F[1]),
      dx_p = as.numeric(pt_s$tab$`Pr(>F)`[1]),
      mean_dist_normal = as.numeric(m_s["normal"]),
      mean_dist_adenoma = as.numeric(m_s["adenoma"]),
      mean_dist_cancer = as.numeric(m_s["cancer"]),
      permutations = as.integer(perms)
    )
  }

  list(perm = perm_tbl, disp = bd_row, within_site_disp = bind_rows(ws_rows), bd_dx = bd_dx)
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

  load_mat <- function(fname, ids) {
    df <- readr::read_tsv(file.path(proc_dir, fname), show_col_types = FALSE) %>%
      mutate(sample_id = as.character(sample_id))
    mat <- as.matrix(df[, -1, drop = FALSE])
    rownames(mat) <- df$sample_id
    mat[ids, , drop = FALSE]
  }

  ids <- meta$sample_id
  gen_raw <- load_mat("baxter_genus_counts.tsv", ids)
  gen_sub <- load_mat("baxter_subsampled_genus_counts.tsv", ids)
  otu_raw <- load_mat("baxter_otu_counts.tsv", ids)

  # Prevalence >= 10% filters for CLR/Aitchison
  gen_prev10 <- gen_raw[, colMeans(gen_raw > 0) >= 0.10, drop = FALSE]
  otu_prev10 <- otu_raw[, colMeans(otu_raw > 0) >= 0.10, drop = FALSE]

  # 5 Distance matrices
  d_ait_gen <- stats::dist(clr_matrix(gen_prev10, 0.5), method = "euclidean")
  d_bray_raw <- vegan::vegdist(tss_matrix(gen_raw), method = "bray")
  d_bray_sub <- vegan::vegdist(tss_matrix(gen_sub), method = "bray")
  d_jacc_raw <- vegan::vegdist((gen_raw > 0) * 1L, method = "jaccard", binary = TRUE)
  d_ait_otu <- stats::dist(clr_matrix(otu_prev10, 0.5), method = "euclidean")

  primary_distance <- "Aitchison_Genus"
  dist_list <- list(
    Aitchison_Genus = d_ait_gen,
    BrayCurtis_Genus_Raw = d_bray_raw,
    BrayCurtis_Genus_Subsampled = d_bray_sub,
    Jaccard_Genus_Raw = d_jacc_raw,
    Aitchison_OTU_Sensitivity = d_ait_otu
  )
  sensitivity_distances <- setdiff(names(dist_list), primary_distance)

  perm_all <- list()
  disp_all <- list()
  ws_disp_all <- list()
  bd_cache <- list()

  for (nm in names(dist_list)) {
    is_prim <- (nm == primary_distance)
    cat(sprintf("[RUN] PERMANOVA + betadisper (incl. blocks=Site & within-Site): %s (n=%d, primary=%s)\n",
                nm, nrow(meta), is_prim))
    res <- run_one_distance(nm, dist_list[[nm]], meta, perms = 999L, is_primary = is_prim)
    perm_all[[nm]] <- res$perm
    disp_all[[nm]] <- res$disp
    ws_disp_all[[nm]] <- res$within_site_disp
    bd_cache[[nm]] <- res$bd_dx
  }

  perm_df <- bind_rows(perm_all)
  disp_df <- bind_rows(disp_all)
  ws_disp_df <- bind_rows(ws_disp_all)

  # Fail-fast guard against silent NA pairwise p-values
  pw_cols <- c("pw_adenoma_normal_p", "pw_cancer_normal_p", "pw_cancer_adenoma_p")
  stopifnot(!any(is.na(disp_df[, pw_cols])))

  # Ordination coordinates: Aitchison Genus PCA + Bray-Curtis Raw PCoA
  pca_ait <- stats::prcomp(clr_matrix(gen_prev10, 0.5), center = TRUE, scale. = FALSE)
  pca_var <- (pca_ait$sdev^2) / sum(pca_ait$sdev^2)
  pcoa_bc <- stats::cmdscale(d_bray_raw, k = 2, eig = TRUE)
  pos_eigs <- pmax(pcoa_bc$eig, 0)
  pcoa_var <- pos_eigs / sum(pos_eigs)

  ord_df <- tibble(
    sample_id = ids,
    dx = as.character(meta$dx),
    Dx_Bin = as.character(meta$Dx_Bin),
    Site = as.character(meta$Site),
    Age = as.numeric(meta$Age),
    Gender = as.character(meta$Gender),
    BMI = as.numeric(meta$BMI),
    library_size = as.numeric(meta$library_size),
    ait_pc1 = as.numeric(pca_ait$x[, 1]),
    ait_pc2 = as.numeric(pca_ait$x[, 2]),
    bray_pcoa1 = as.numeric(pcoa_bc$points[, 1]),
    bray_pcoa2 = as.numeric(pcoa_bc$points[, 2]),
    dist_centroid_aitchison = as.numeric(bd_cache$Aitchison_Genus$distances),
    dist_centroid_bray = as.numeric(bd_cache$BrayCurtis_Genus_Raw$distances)
  )

  readr::write_csv(perm_df, file.path(tab_dir, "stage2_permanova_summary.csv"))
  readr::write_csv(disp_df, file.path(tab_dir, "stage2_betadisper_summary.csv"))
  readr::write_csv(ws_disp_df, file.path(tab_dir, "stage2_within_site_betadisper.csv"))
  readr::write_csv(ord_df, file.path(tab_dir, "stage2_ordination_coords.csv"))

  summary_json <- list(
    schema_version = "3.0",
    stage = "02_beta_diversity_and_dispersion",
    seed = 42L,
    primary_distance = primary_distance,
    sensitivity_distances = sensitivity_distances,
    n_samples_complete = nrow(meta),
    n_samples_total = nrow(meta_all),
    n_genera_total = ncol(gen_raw),
    n_genera_prev10 = ncol(gen_prev10),
    n_otus_prev10 = ncol(otu_prev10),
    permutations = 999L,
    aitchison_pca_var_pc1_pc2 = c(round(pca_var[1], 4), round(pca_var[2], 4)),
    bray_pcoa_var_ax1_ax2 = c(round(pcoa_var[1], 4), round(pcoa_var[2], 4)),
    permanova_summary = perm_df,
    betadisper_summary = disp_df,
    within_site_betadisper = ws_disp_df
  )
  jsonlite::write_json(
    summary_json, file.path(tab_dir, "stage2_beta_summary.json"),
    auto_unbox = TRUE, pretty = TRUE
  )
  cat("[OK] Stage 2 beta-diversity & dispersion complete (0 NA pairwise p-values).\n")
}

main()
