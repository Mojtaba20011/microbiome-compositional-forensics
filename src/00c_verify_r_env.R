# Verify R/Bioconductor microbiome environment and record sessionInfo().

pkgs <- c(
  "ANCOMBC", "vegan", "decontam", "phyloseq", "ALDEx2",
  "lme4", "jsonlite", "dplyr", "tidyr", "readr", "tibble"
)
suppressPackageStartupMessages({
  library(ANCOMBC)
  library(vegan)
  library(decontam)
  library(phyloseq)
  library(ALDEx2)
  library(lme4)
  library(jsonlite)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
})

cat("=== Function Checks ===\n")
cat("ANCOMBC::ancombc2:", exists("ancombc2", where = asNamespace("ANCOMBC")), "\n")
cat("vegan::adonis2:", exists("adonis2", where = asNamespace("vegan")), "\n")
cat("vegan::betadisper:", exists("betadisper", where = asNamespace("vegan")), "\n")
cat("decontam::isContaminant:", exists("isContaminant", where = asNamespace("decontam")), "\n")
cat("ALDEx2::aldex:", exists("aldex", where = asNamespace("ALDEx2")), "\n")

cat("\n=== Package Versions ===\n")
for (p in pkgs) {
  cat(sprintf("%-12s %s\n", p, as.character(packageVersion(p))))
}

cat("\n=== Maaslin2 Status ===\n")
cat(
  "Maaslin2 installed:",
  requireNamespace("Maaslin2", quietly = TRUE),
  "(omitted: bioconda biobase conflict with r-base=4.4 + ANCOMBC)\n"
)

cat("\n=== sessionInfo() ===\n")
print(sessionInfo())
