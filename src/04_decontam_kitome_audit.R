# Stage 4: Kitome & Low-Biomass Decontamination Audit (decontam).
# Part A: Cohort B (Davis/Proctor Oral 16S) — Reference-based Proxy Benchmark
#         against Salter (2014) & HOMD reference lists (NOT definitive ground truth).
# Part B: Cohort C (Karstens Mock Dilution D0-D8 + n=1 Blank) — Exact ZymoBIOMICS
#         9-ASV Mock Titration (frequency mode only; prevalence mode unavailable at n_blank=1).

set.seed(42L)

suppressPackageStartupMessages({
  library(decontam)
  library(phyloseq)
  library(vegan)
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

safe_div <- function(a, b) ifelse(b == 0, NA_real_, a / b)

binom_ci <- function(k, n, conf = 0.95) {
  if (is.na(k) || is.na(n) || n <= 0) {
    return(c(NA_real_, NA_real_))
  }
  as.numeric(stats::binom.test(as.integer(k), as.integer(n), conf.level = conf)$conf.int)
}

run_oral_audit <- function(repo_root, tab_dir) {
  cat("[RUN] Stage 4A: Davis/Proctor Oral 16S Reference-based Proxy Benchmark...\n")
  raw_b <- file.path(repo_root, "data", "raw", "davis_oral_decontam")
  env <- new.env(parent = emptyenv())
  load(file.path(raw_b, "hypo_sa1_0001_DADA2_ps_new.Rdata"), envir = env)
  ps_raw <- env$ps

  sd_raw <- as(sample_data(ps_raw), "data.frame")
  keep_s <- (as.character(sd_raw$X.SampleID) != "P1104C08703R00") &
            (as.character(sd_raw$Extraction.Protocol) == "plate") &
            (as.character(sd_raw$Replicate) == "R00")
  keep_s[is.na(keep_s)] <- FALSE
  ps <- prune_samples(keep_s, ps_raw)
  ps <- prune_taxa(taxa_sums(ps) > 1, ps)
  ps <- prune_samples(sample_sums(ps) > 0, ps)

  sd <- as(sample_data(ps), "data.frame")
  sd$is.neg <- sd$Sample_or_Control == "Control Sample"
  sample_data(ps) <- sample_data(sd)

  # Orthogonal reference proxy databases (NOT sample-level ground truth)
  tax_ann <- readr::read_csv(file.path(raw_b, "TAXannotate.csv"), show_col_types = FALSE)
  salter <- readr::read_csv(file.path(raw_b, "contamination_database.csv"), show_col_types = FALSE)
  homd <- readr::read_csv(file.path(raw_b, "oral_database.csv"), show_col_types = FALSE)
  salter_g <- unique(trimws(na.omit(salter$Genus)))
  homd_g <- unique(trimws(na.omit(homd$Genus)))

  tn <- taxa_names(ps)
  ta <- tax_ann[match(tn, tax_ann$Id), ]
  genus_rec <- ifelse(
    !is.na(ta$Taxonomy_recommendation) & ta$Taxonomy_recommendation == "GenusHOMD",
    as.character(ta$GenusHOMD),
    ifelse(!is.na(ta$GenusSILVA) & ta$GenusSILVA != "", as.character(ta$GenusSILVA), as.character(ta$Genus))
  )
  genus_rec <- trimws(genus_rec)
  in_salter <- genus_rec %in% salter_g
  in_homd <- genus_rec %in% homd_g
  ref_class <- ifelse(in_salter & !in_homd, "Salter_only",
               ifelse(in_homd & !in_salter, "HOMD_only",
               ifelse(in_salter & in_homd, "Both", "Neither")))

  otu_mat <- as(otu_table(ps), "matrix")
  if (taxa_are_rows(ps)) otu_mat <- t(otu_mat)
  true_idx <- !sd$is.neg
  reads_in_true <- colSums(otu_mat[true_idx, , drop = FALSE])
  total_salter_reads <- sum(reads_in_true[ref_class == "Salter_only"])
  total_homd_reads <- sum(reads_in_true[ref_class == "HOMD_only"])

  modes <- list(
    list(name = "frequency_pooled_0.1", method = "frequency", threshold = 0.1, batch = NULL),
    list(name = "prevalence_pooled_0.1", method = "prevalence", threshold = 0.1, batch = NULL),
    list(name = "prevalence_pooled_0.5", method = "prevalence", threshold = 0.5, batch = NULL),
    list(name = "combined_pooled_0.1", method = "combined", threshold = 0.1, batch = NULL),
    list(name = "combined_batch_plate_0.1", method = "combined", threshold = 0.1, batch = "PlateName")
  )

  rows <- list()
  for (m in modes) {
    set.seed(42L)
    if (is.null(m$batch)) {
      res <- decontam::isContaminant(
        ps, method = m$method, conc = "quant_reading", neg = "is.neg", threshold = m$threshold
      )
    } else {
      res <- decontam::isContaminant(
        ps, method = m$method, conc = "quant_reading", neg = "is.neg",
        batch = m$batch, threshold = m$threshold
      )
    }
    flagged <- ifelse(is.na(res$contaminant), FALSE, res$contaminant)
    s_flag <- sum(flagged & ref_class == "Salter_only")
    s_unflag <- sum(!flagged & ref_class == "Salter_only")
    h_flag <- sum(flagged & ref_class == "HOMD_only")
    h_pres <- sum(!flagged & ref_class == "HOMD_only")
    s_ci <- binom_ci(s_flag, s_flag + s_unflag)
    h_ci <- binom_ci(h_pres, h_pres + h_flag)
    salter_reads_rm <- sum(reads_in_true[flagged & ref_class == "Salter_only"])
    homd_reads_rm <- sum(reads_in_true[flagged & ref_class == "HOMD_only"])

    rows[[m$name]] <- tibble(
      mode = m$name,
      method = m$method,
      threshold = m$threshold,
      batch = ifelse(is.null(m$batch), "pooled", m$batch),
      n_flagged_total = sum(flagged),
      salter_proxy_flagged = s_flag,
      salter_proxy_unflagged = s_unflag,
      homd_proxy_flagged = h_flag,
      homd_proxy_preserved = h_pres,
      salter_proxy_agreement = round(safe_div(s_flag, s_flag + s_unflag), 4),
      salter_proxy_agreement_ci95_low = round(s_ci[1], 4),
      salter_proxy_agreement_ci95_high = round(s_ci[2], 4),
      homd_proxy_preservation = round(safe_div(h_pres, h_pres + h_flag), 4),
      homd_proxy_preservation_ci95_low = round(h_ci[1], 4),
      homd_proxy_preservation_ci95_high = round(h_ci[2], 4),
      proxy_precision = round(safe_div(s_flag, s_flag + h_flag), 4),
      proxy_fpr = round(safe_div(h_flag, h_flag + h_pres), 4),
      pct_salter_reads_removed = round(100 * safe_div(salter_reads_rm, total_salter_reads), 2),
      pct_homd_reads_removed = round(100 * safe_div(homd_reads_rm, total_homd_reads), 2)
    )
  }

  bench_df <- bind_rows(rows)
  readr::write_csv(bench_df, file.path(tab_dir, "stage4_oral_decontam_benchmark.csv"))
  n_both <- sum(ref_class == "Both")
  n_neither <- sum(ref_class == "Neither")
  list(
    benchmark_type = "reference_based_proxy_benchmark",
    note = "Salter (2014) and HOMD are reference proxy lists, not sample-level definitive ground truth.",
    n_samples_clean = nsamples(ps),
    n_true_samples = sum(!sd$is.neg),
    n_controls = sum(sd$is.neg),
    n_taxa_clean = ntaxa(ps),
    n_salter_only_asvs = sum(ref_class == "Salter_only"),
    n_homd_only_asvs = sum(ref_class == "HOMD_only"),
    n_both_asvs = n_both,
    n_neither_asvs = n_neither,
    pct_unclassifiable_asvs = round(100 * (n_both + n_neither) / ntaxa(ps), 2),
    total_salter_only_reads_true_samples = as.numeric(total_salter_reads),
    total_homd_only_reads_true_samples = as.numeric(total_homd_reads),
    benchmark = bench_df
  )
}

run_mock_audit <- function(repo_root, tab_dir) {
  cat("[RUN] Stage 4B: Karstens Mock Dilution titration benchmark (n_blanks=1, freq mode only)...\n")
  raw_c <- file.path(repo_root, "data", "raw", "karstens_mock_dilution")
  env <- new.env(parent = emptyenv())
  load(file.path(raw_c, "mockDilutions.RData"), envir = env)
  ps_all <- env$ps

  exact_mock <- c("ASV_1", "ASV_2", "ASV_3", "ASV_4", "ASV_5", "ASV_6", "ASV_7", "ASV_8", "ASV_10")

  otu_all <- as(otu_table(ps_all), "matrix")
  if (taxa_are_rows(ps_all)) otu_all <- t(otu_all)
  sd_all <- as(sample_data(ps_all), "data.frame")

  is_mock_all <- colnames(otu_all) %in% exact_mock
  rs_all <- rowSums(otu_all)
  raw_curve <- tibble(
    sample_id = rownames(otu_all),
    description = as.character(sd_all$Description),
    dna_conc = as.numeric(sd_all$DNA_conc),
    is_neg = as.logical(sd_all$is.neg),
    library_size = as.numeric(rs_all),
    mock_exact9_reads = as.numeric(rowSums(otu_all[, is_mock_all, drop = FALSE])),
    mock_exact9_pct = round(100 * rowSums(otu_all[, is_mock_all, drop = FALSE]) / rs_all, 2),
    kitome_pct = round(100 * (1 - rowSums(otu_all[, is_mock_all, drop = FALSE]) / rs_all), 2),
    observed_asvs = as.integer(rowSums(otu_all > 0)),
    shannon_raw = round(as.numeric(vegan::diversity(otu_all, index = "shannon")), 4)
  )
  readr::write_csv(raw_curve, file.path(tab_dir, "stage4_mock_dilution_curve.csv"))

  # Subset to D0-D8 (n = 9) with non-zero taxa for frequency & naive benchmarks
  ps_mock <- prune_samples(!sd_all$is.neg, ps_all)
  ps_mock <- prune_taxa(taxa_sums(ps_mock) > 0, ps_mock)
  otu_m <- as(otu_table(ps_mock), "matrix")
  if (taxa_are_rows(ps_mock)) otu_m <- t(otu_m)
  taxa_m <- colnames(otu_m)
  is_mock_m <- taxa_m %in% exact_mock
  is_contam_truth <- !is_mock_m

  n_blanks <- sum(sd_all$is.neg)
  blank_row <- otu_all[which(sd_all$is.neg)[1], taxa_m]
  rel_m <- sweep(otu_m, 1, rowSums(otu_m), "/")
  max_rel <- apply(rel_m, 2, max)

  set.seed(42L)
  dec_01 <- decontam::isContaminant(ps_mock, method = "frequency", conc = "DNA_conc", threshold = 0.1)$contaminant
  set.seed(42L)
  dec_03 <- decontam::isContaminant(ps_mock, method = "frequency", conc = "DNA_conc", threshold = 0.3)$contaminant
  set.seed(42L)
  dec_05 <- decontam::isContaminant(ps_mock, method = "frequency", conc = "DNA_conc", threshold = 0.5)$contaminant

  flags_list <- list(
    decontam_freq_0.1 = ifelse(is.na(dec_01), FALSE, dec_01),
    decontam_freq_0.3 = ifelse(is.na(dec_03), FALSE, dec_03),
    decontam_freq_0.5 = ifelse(is.na(dec_05), FALSE, dec_05),
    naive_relabund_0.1pct = max_rel < 0.001,
    naive_relabund_1pct = max_rel < 0.01,
    naive_blank_subtraction = blank_row > 0
  )

  metric_rows <- list()
  post_rows <- list()

  for (nm in names(flags_list)) {
    fl <- flags_list[[nm]]
    tp <- sum(fl & is_contam_truth)
    fn <- sum(!fl & is_contam_truth)
    fp <- sum(fl & is_mock_m)
    tn_cnt <- sum(!fl & is_mock_m)
    prec <- safe_div(tp, tp + fp)
    rec <- safe_div(tp, tp + fn)
    spec <- safe_div(tn_cnt, tn_cnt + fp)
    f1 <- ifelse(is.na(prec) || is.na(rec) || (prec + rec) == 0, NA_real_, 2 * prec * rec / (prec + rec))
    prec_ci <- binom_ci(tp, tp + fp)
    rec_ci <- binom_ci(tp, tp + fn)
    spec_ci <- binom_ci(tn_cnt, tn_cnt + fp)

    metric_rows[[nm]] <- tibble(
      strategy = nm,
      n_taxa_evaluated = length(taxa_m),
      n_flagged = sum(fl),
      TP_contam = tp,
      FN_contam = fn,
      FP_mock_removed = fp,
      TN_mock_kept = tn_cnt,
      precision = round(prec, 4),
      precision_ci95_low = round(prec_ci[1], 4),
      precision_ci95_high = round(prec_ci[2], 4),
      recall = round(rec, 4),
      recall_ci95_low = round(rec_ci[1], 4),
      recall_ci95_high = round(rec_ci[2], 4),
      f1_score = round(f1, 4),
      specificity_mock = round(spec, 4),
      specificity_ci95_low = round(spec_ci[1], 4),
      specificity_ci95_high = round(spec_ci[2], 4)
    )

    otu_clean <- otu_m[, !fl, drop = FALSE]
    is_mock_c <- colnames(otu_clean) %in% exact_mock
    rs_c <- rowSums(otu_clean)
    mock_pct_c <- ifelse(rs_c > 0, round(100 * rowSums(otu_clean[, is_mock_c, drop = FALSE]) / rs_c, 2), NA_real_)
    sh_c <- ifelse(rs_c > 0, round(as.numeric(vegan::diversity(otu_clean, index = "shannon")), 4), NA_real_)
    post_rows[[nm]] <- tibble(
      strategy = nm,
      sample_id = rownames(otu_clean),
      observed_asvs = as.integer(rowSums(otu_clean > 0)),
      mock_exact9_pct = mock_pct_c,
      shannon = sh_c,
      reads_retained = as.numeric(rs_c)
    )
  }

  metrics_df <- bind_rows(metric_rows)
  post_df <- bind_rows(post_rows)
  readr::write_csv(metrics_df, file.path(tab_dir, "stage4_mock_decontam_metrics.csv"))
  readr::write_csv(post_df, file.path(tab_dir, "stage4_mock_postclean_curve.csv"))

  list(
    benchmark_type = "mock_dilution_titration_frequency_only",
    n_blanks = as.integer(n_blanks),
    prevalence_mode_available = (n_blanks >= 2L),
    note = "Only n=1 extraction blank available; prevalence-mode decontam cannot be evaluated reliably on Cohort C.",
    n_dilution_samples = nrow(otu_m),
    n_taxa_in_dilutions = ncol(otu_m),
    n_exact_mock_asvs = sum(is_mock_m),
    n_true_contaminant_asvs = sum(is_contam_truth),
    n_mock_asvs_present_in_blank = sum(blank_row[is_mock_m] > 0),
    dilution_curve = raw_curve,
    metrics = metrics_df
  )
}

main <- function() {
  repo_root <- get_repo_root()
  tab_dir <- file.path(repo_root, "results", "tables")
  dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

  oral_res <- run_oral_audit(repo_root, tab_dir)
  mock_res <- run_mock_audit(repo_root, tab_dir)

  summary_json <- list(
    schema_version = "3.0",
    stage = "04_decontam_kitome_audit",
    seed = 42L,
    cohort_b_oral = oral_res,
    cohort_c_mock = mock_res
  )
  jsonlite::write_json(
    summary_json, file.path(tab_dir, "stage4_decontam_summary.json"),
    auto_unbox = TRUE, pretty = TRUE
  )
  cat("[OK] Stage 4 decontam audit complete (Proxy Benchmark + 95% Clopper-Pearson CIs).\n")
}

main()
