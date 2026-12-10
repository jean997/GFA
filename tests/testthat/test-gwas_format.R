## Formatting and aligning GWAS summary statistics.

gwas_input <- function(){
  data.frame(id = c("rs1", "rs2", "rs3", "rs4", "rs5", "rs6", "rs7", "rs7", "rs8"),
             b = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9),
             s = rep(0.1, 9),
             ea = c("A", "G", "T", "c", "A", "AT", "A", "A", "C"),
             oa = c("G", "A", "C", "t", "T", "G", "C", "C", "A"),
             freq = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.7, 0.8))
}

test_that("gwas_format aligns alleles so A1 is A, flipping effects and allele frequencies", {
  X <- quiet(gwas_format(gwas_input(), snp = "id", beta_hat = "b", se = "s", A1 = "ea", A2 = "oa",
                         allele_freq = "freq"))
  expect_equal(names(X), c("chrom", "pos", "snp", "A1", "A2", "beta_hat", "se", "p_value",
                           "sample_size", "allele_freq"))
  X <- as.data.frame(X)
  rownames(X) <- X$snp
  ## rs5 (A/T) is strand ambiguous, rs6 has an illegal allele and rs7 is duplicated
  expect_setequal(X$snp, c("rs1", "rs2", "rs3", "rs4", "rs8"))
  expect_true(all(X$A1 == "A"))
  ## rs1: A/G, unchanged
  expect_equal(X["rs1", c("A2", "beta_hat", "allele_freq")], data.frame(A2 = "G", beta_hat = 0.1, allele_freq = 0.1),
               ignore_attr = TRUE)
  ## rs2: G/A, alleles swapped
  expect_equal(X["rs2", c("A2", "beta_hat", "allele_freq")], data.frame(A2 = "G", beta_hat = -0.2, allele_freq = 0.8),
               ignore_attr = TRUE)
  ## rs3: T/C is A/G on the other strand
  expect_equal(X["rs3", c("A2", "beta_hat", "allele_freq")], data.frame(A2 = "G", beta_hat = 0.3, allele_freq = 0.3),
               ignore_attr = TRUE)
  ## rs4: c/t (lower case) is G/A on the other strand, so alleles are swapped
  expect_equal(X["rs4", c("A2", "beta_hat", "allele_freq")], data.frame(A2 = "G", beta_hat = -0.4, allele_freq = 0.6),
               ignore_attr = TRUE)
  ## rs8: C/A, alleles swapped
  expect_equal(X["rs8", c("A2", "beta_hat", "allele_freq")], data.frame(A2 = "C", beta_hat = -0.9, allele_freq = 0.2),
               ignore_attr = TRUE)
  ## p-values are computed when missing
  expect_equal(X$p_value, 2*pnorm(-abs(X$beta_hat/X$se)))
})

test_that("gwas_format fills in optional columns and accepts a numeric sample size", {
  X <- quiet(gwas_format(gwas_input(), snp = "id", beta_hat = "b", se = "s", A1 = "ea", A2 = "oa",
                         sample_size = 1000, compute_pval = FALSE))
  expect_true(all(X$sample_size == 1000))
  expect_true(all(is.na(X$p_value)))
  expect_true(all(is.na(X$chrom)))
  expect_true(all(is.na(X$allele_freq)))
  expect_error(gwas_format(gwas_input(), snp = "id", beta_hat = "b", se = "s", A1 = "ea"), "required")
})

test_that("gwas_format writes to a file when output_file is given", {
  f <- tempfile(fileext = ".tsv")
  res <- quiet(gwas_format(gwas_input(), snp = "id", beta_hat = "b", se = "s", A1 = "ea", A2 = "oa",
                           output_file = f))
  expect_null(res)
  X <- readr::read_tsv(f, show_col_types = FALSE)
  expect_equal(nrow(X), 5)
  unlink(f)
})

test_that("remove_ambiguous removes A/T and C/G variants in either case", {
  X <- data.frame(A1 = c("A", "T", "C", "G", "A"), A2 = c("T", "A", "G", "C", "G"))
  expect_equal(nrow(remove_ambiguous(X)), 1)
  expect_equal(nrow(remove_ambiguous(data.frame(A1 = tolower(X$A1), A2 = tolower(X$A2)), upper = FALSE)), 1)
})
