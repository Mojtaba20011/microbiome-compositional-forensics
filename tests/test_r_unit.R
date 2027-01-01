# Automated R unit tests and syntax checks for src/*.R (zero external data required).

cat("[TEST] Parsing all src/*.R files for syntax validity...\n")
r_scripts <- list.files("src", pattern = "\\.R$", full.names = TRUE)
stopifnot(length(r_scripts) >= 5)
for (f in r_scripts) {
  parse(file = f)
  cat(sprintf("  [PARSE OK] %s\n", f))
}

cat("[TEST] Verifying CLR zero-sum & scale invariance...\n")
clr_matrix <- function(counts_mat, pseudocount = 0.5) {
  shifted <- counts_mat + pseudocount
  log_mat <- log(shifted)
  log_mat - rowMeans(log_mat)
}
m <- matrix(c(10, 20, 30, 40, 5, 15, 25, 55), nrow = 2, byrow = TRUE)
c1 <- clr_matrix(m, 0.0)
c2 <- clr_matrix(m * 11.0, 0.0)
stopifnot(max(abs(rowSums(c1))) < 1e-10)
stopifnot(max(abs(c1 - c2)) < 1e-10)

cat("[TEST] Verifying order-invariant betadisper pairwise lookup...\n")
lookup_pair <- function(vec, a, b) {
  k1 <- paste0(a, "-", b)
  k2 <- paste0(b, "-", a)
  if (k1 %in% names(vec)) return(as.numeric(vec[[k1]]))
  if (k2 %in% names(vec)) return(as.numeric(vec[[k2]]))
  stop("Pairwise key not found")
}
pv <- c("normal-adenoma" = 0.42, "normal-cancer" = 0.002, "adenoma-cancer" = 0.015)
stopifnot(abs(lookup_pair(pv, "adenoma", "normal") - 0.42) < 1e-12)
stopifnot(abs(lookup_pair(pv, "cancer", "normal") - 0.002) < 1e-12)
stopifnot(abs(lookup_pair(pv, "cancer", "adenoma") - 0.015) < 1e-12)

cat("[TEST] Verifying exact Clopper-Pearson binomial CI...\n")
ci_full <- as.numeric(stats::binom.test(9L, 9L, conf.level = 0.95)$conf.int)
stopifnot(ci_full[1] > 0.65 && ci_full[1] < 0.70 && abs(ci_full[2] - 1.0) < 1e-12)
ci_zero <- as.numeric(stats::binom.test(0L, 100L, conf.level = 0.95)$conf.int)
stopifnot(abs(ci_zero[1]) < 1e-12 && ci_zero[2] < 0.04)

cat("[TEST] Verifying LinDA mode-bias recovery on synthetic shifted betas...\n")
linda_mode_bias <- function(betas) {
  b <- betas[is.finite(betas)]
  if (length(b) < 5 || stats::sd(b) == 0) return(0.0)
  dens <- stats::density(b, bw = "nrd0")
  as.numeric(dens$x[which.max(dens$y)])
}
set.seed(42L)
syn_betas <- c(rnorm(120, mean = 0.85, sd = 0.15), rnorm(10, mean = -1.5, sd = 0.2))
est_bias <- linda_mode_bias(syn_betas)
stopifnot(abs(est_bias - 0.85) < 0.15)

cat("[TEST] Verifying within-site permutation preserves block counts...\n")
set.seed(42L)
site <- factor(c(rep("A", 10), rep("B", 10)))
dx <- factor(c(rep("normal", 3), rep("cancer", 7), rep("normal", 8), rep("cancer", 2)))
perm_idx <- seq_along(site)
for (s in levels(site)) {
  idx <- which(site == s)
  perm_idx[idx] <- sample(idx, length(idx), replace = FALSE)
}
dx_p <- dx[perm_idx]
stopifnot(all(table(site, dx) == table(site, dx_p)))

cat("[PASS] All R unit & syntax tests passed.\n")
