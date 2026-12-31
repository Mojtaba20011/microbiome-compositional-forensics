# Export Cohort B (Davis/Proctor Oral 16S) and Cohort C (Karstens Mock Dilution)
# phyloseq objects from .RData/.Rdata files into clean TSV tables in data/processed/.

set.seed(42L)

suppressPackageStartupMessages({
  library(phyloseq)
  library(readr)
  library(tibble)
  library(dplyr)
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

export_phyloseq <- function(ps, prefix, out_dir, all_objects_info, chosen_name) {
  otu <- as(otu_table(ps), "matrix")
  tar <- taxa_are_rows(ps)
  if (tar) {
    otu <- t(otu)
  }
  # Ensure integer counts and non-negative finite values
  is_finite_all <- all(is.finite(otu))
  min_val <- min(otu, na.rm = TRUE)
  is_int <- is_finite_all && all(otu == floor(otu))

  orig_taxa <- colnames(otu)
  looks_like_seq <- mean(nchar(orig_taxa) >= 50 & grepl("^[ACGTNacgtn]+$", orig_taxa)) > 0.5
  if (looks_like_seq) {
    taxon_ids <- sprintf("ASV_%05d", seq_along(orig_taxa))
    seq_col <- orig_taxa
  } else {
    taxon_ids <- orig_taxa
    seq_col <- rep(NA_character_, length(orig_taxa))
  }
  colnames(otu) <- taxon_ids

  sample_ids <- rownames(otu)
  counts_df <- as_tibble(otu) %>%
    mutate(sample_id = sample_ids, .before = 1)
  counts_path <- file.path(out_dir, paste0(prefix, "_counts.tsv"))
  readr::write_tsv(counts_df, counts_path)

  # Taxonomy table
  tax_ranks <- character(0)
  if (!is.null(tax_table(ps, errorIfNULL = FALSE))) {
    tax_mat <- as(tax_table(ps), "matrix")
    tax_ranks <- colnames(tax_mat)
    # Align rows strictly to original taxa order
    tax_mat <- tax_mat[orig_taxa, , drop = FALSE]
    tax_df <- as_tibble(tax_mat) %>%
      mutate(taxon_id = taxon_ids, sequence = seq_col, .before = 1)
  } else {
    tax_df <- tibble(taxon_id = taxon_ids, sequence = seq_col)
  }
  tax_path <- file.path(out_dir, paste0(prefix, "_taxonomy.tsv"))
  readr::write_tsv(tax_df, tax_path)

  # Sample metadata table
  meta_cols <- character(0)
  if (!is.null(sample_data(ps, errorIfNULL = FALSE))) {
    meta_df_raw <- as(sample_data(ps), "data.frame")
    meta_df_raw <- meta_df_raw[sample_ids, , drop = FALSE]
    meta_cols <- colnames(meta_df_raw)
    meta_df <- as_tibble(meta_df_raw) %>%
      mutate(sample_id = sample_ids, .before = 1)
  } else {
    meta_df <- tibble(sample_id = sample_ids)
  }
  meta_path <- file.path(out_dir, paste0(prefix, "_metadata.tsv"))
  readr::write_tsv(meta_df, meta_path)

  lib_sizes <- rowSums(otu)
  list(
    prefix = prefix,
    chosen_object = chosen_name,
    all_objects = all_objects_info,
    taxa_are_rows_original = tar,
    n_samples = nrow(otu),
    n_taxa = ncol(otu),
    total_reads = as.numeric(sum(otu)),
    min_lib_size = as.numeric(min(lib_sizes)),
    median_lib_size = as.numeric(stats::median(lib_sizes)),
    max_lib_size = as.numeric(max(lib_sizes)),
    min_value = as.numeric(min_val),
    all_finite = is_finite_all,
    all_integer = is_int,
    taxa_renamed_from_sequence = looks_like_seq,
    taxonomy_ranks = tax_ranks,
    metadata_columns = meta_cols,
    exported_files = c(
      basename(counts_path),
      basename(tax_path),
      basename(meta_path)
    )
  )
}

inspect_rdata_and_export <- function(rdata_path, prefix, out_dir) {
  env <- new.env(parent = emptyenv())
  loaded <- load(rdata_path, envir = env)
  all_info <- list()
  ps_candidates <- list()
  for (nm in loaded) {
    obj <- get(nm, envir = env)
    cls <- paste(class(obj), collapse = ",")
    entry <- list(name = nm, class = cls)
    if (inherits(obj, "phyloseq")) {
      entry$nsamples <- nsamples(obj)
      entry$ntaxa <- ntaxa(obj)
      ps_candidates[[nm]] <- obj
    } else if (is.data.frame(obj) || is.matrix(obj)) {
      entry$nrow <- nrow(obj)
      entry$ncol <- ncol(obj)
    } else if (is.atomic(obj)) {
      entry$length <- length(obj)
    }
    all_info[[nm]] <- entry
  }

  if (length(ps_candidates) == 0) {
    stop(sprintf("No phyloseq object found in %s (objects: %s)", rdata_path, paste(loaded, collapse = ", ")))
  }

  # Prefer object with largest nsamples * ntaxa when multiple phyloseq objects exist
  scores <- sapply(ps_candidates, function(x) as.numeric(nsamples(x)) * as.numeric(ntaxa(x)))
  chosen_name <- names(which.max(scores))
  export_phyloseq(ps_candidates[[chosen_name]], prefix, out_dir, all_info, chosen_name)
}

main <- function() {
  repo_root <- get_repo_root()
  raw_dir <- file.path(repo_root, "data", "raw")
  out_dir <- file.path(repo_root, "data", "processed")
  audit_dir <- file.path(repo_root, "results", "audits")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(audit_dir, recursive = TRUE, showWarnings = FALSE)

  davis_path <- file.path(raw_dir, "davis_oral_decontam", "hypo_sa1_0001_DADA2_ps_new.Rdata")
  karstens_path <- file.path(raw_dir, "karstens_mock_dilution", "mockDilutions.RData")

  davis_summary <- inspect_rdata_and_export(davis_path, "davis_oral", out_dir)
  karstens_summary <- inspect_rdata_and_export(karstens_path, "karstens_mock", out_dir)

  summary_obj <- list(
    schema_version = "3.0",
    stage = "01b_export_rdata_tables",
    r_version = R.version.string,
    seed = 42L,
    cohorts = list(
      davis_oral = davis_summary,
      karstens_mock = karstens_summary
    )
  )

  out_json <- file.path(audit_dir, "rdata_export_summary.json")
  jsonlite::write_json(summary_obj, out_json, auto_unbox = TRUE, pretty = TRUE)
  cat(sprintf("[OK] Exported Davis (%d x %d) and Karstens (%d x %d)\n",
              davis_summary$n_samples, davis_summary$n_taxa,
              karstens_summary$n_samples, karstens_summary$n_taxa))
}

main()
