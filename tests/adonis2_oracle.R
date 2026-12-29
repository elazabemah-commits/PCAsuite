# Independent vegan oracle for sequential Type I PERMANOVA observed statistics.
# Run: Rscript tests/adonis2_oracle.R [output_directory]
# Python test 68 compares the SAME standardized matrix in free and blocked fits.

if (!requireNamespace("vegan", quietly = TRUE)) {
  stop("Install vegan before running this oracle: install.packages('vegan')")
}
if (!requireNamespace("permute", quietly = TRUE)) {
  stop("Install permute before running this oracle: install.packages('permute')")
}

args <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args) >= 1) args[1] else tempdir()
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

make_case <- function(name, fa, fb, traits, rank_deficient = FALSE) {
  n <- nrow(traits)
  z <- rnorm(n)
  z2 <- if (rank_deficient) z else rnorm(n)
  design <- data.frame(fa = factor(fa), fb = factor(fb), z = z, z2 = z2)
  block <- factor(rep(seq_len(n / 4), each = 4))

  # Standardize traits the same way the Python pipeline does for the oracle.
  traits_analyzed <- scale(traits, center = TRUE, scale = TRUE)

  fit <- vegan::adonis2(traits_analyzed ~ fa * fb * z * z2, data = design,
                        method = "euclidean", permutations = 19,
                        by = "terms")
  n_terms <- 15L
  stopifnot(nrow(fit) == n_terms + 2L)

  # Restricted permutations must leave all observed df/SS unchanged.
  control <- permute::how(nperm = 19)
  permute::setBlocks(control) <- block
  fit_blocked <- vegan::adonis2(traits_analyzed ~ fa * fb * z * z2, data = design,
                                method = "euclidean", permutations = control,
                                by = "terms")
  stopifnot(isTRUE(all.equal(fit$Df, fit_blocked$Df)))
  stopifnot(isTRUE(all.equal(fit$SumOfSqs, fit_blocked$SumOfSqs)))

  input <- data.frame(trait1 = traits_analyzed[, 1],
                      trait2 = traits_analyzed[, 2],
                      trait3 = traits_analyzed[, 3], design, block = block)
  reference <- data.frame(
    term = rownames(fit)[seq_len(n_terms)],
    df = fit$Df[seq_len(n_terms)],
    ss = fit$SumOfSqs[seq_len(n_terms)],
    r2 = fit$R2[seq_len(n_terms)],
    f = fit$F[seq_len(n_terms)])
  reference_blocked <- data.frame(
    term = rownames(fit_blocked)[seq_len(n_terms)],
    df = fit_blocked$Df[seq_len(n_terms)],
    ss = fit_blocked$SumOfSqs[seq_len(n_terms)],
    r2 = fit_blocked$R2[seq_len(n_terms)],
    f = fit_blocked$F[seq_len(n_terms)])
  write.csv(input, file.path(outdir, paste0(name, "_input.csv")),
            row.names = FALSE)
  write.csv(reference, file.path(outdir, paste0(name, "_reference.csv")),
            row.names = FALSE)
  write.csv(reference_blocked,
            file.path(outdir, paste0(name, "_blocked_reference.csv")),
            row.names = FALSE)
  cat(name, "vegan free/blocked observed-statistic oracles generated.\n")
}

n <- 48
traits <- matrix(rnorm(n * 3), nrow = n, ncol = 3)
make_case("balanced", rep(c("a", "b", "c", "d"), each = 12),
          rep(c("u", "v"), each = 24), traits, FALSE)

fa_unbalanced <- rep(c("a", "b", "c", "d"), c(18, 14, 10, 6))
fb_unbalanced <- rep(c("u", "v"), c(17, 31))
traits_unbalanced <- matrix(rnorm(n * 3), nrow = n, ncol = 3)
make_case("unbalanced", fa_unbalanced, fb_unbalanced,
          traits_unbalanced, FALSE)

# z2 == z deliberately creates rank-deficient main and interaction columns.
traits_rank <- matrix(rnorm(n * 3), nrow = n, ncol = 3)
make_case("rank_deficient", rep(c("a", "b", "c", "d"), each = 12),
          rep(c("u", "v"), each = 24), traits_rank, TRUE)

cat("All vegan oracle files written to", outdir, "\n")
