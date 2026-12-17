test_that("BETA input passes through with expected columns", {
  out <- standardize_sumstats(read_sumstats(ext("trait3_gwascatalog.tsv")))
  expect_named(out, c("SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P", "N",
                      "MAF"))
  expect_equal(attr(out, "effect_from"), "BETA")
  expect_equal(attr(out, "n_type"), "N")
  log <- attr(out, "qc_log")
  expect_equal(log$removed[log$step == "missing effect"], 1)
  expect_equal(log$removed[log$step == "non-SNP or invalid alleles"], 3)
  expect_equal(log$removed[log$step == "duplicated SNP ID"], 2)
  expect_equal(nrow(out), 396)
  expect_true(all(out$P > 0))
  expect_true(all(out$MAF <= 0.5))
  expect_s3_class(attr(out, "colmap"), "gsem_colmap")
})

test_that("OR is converted to log(OR) and non-positive OR dropped", {
  df <- data.frame(SNP = paste0("rs", 1:4), A1 = "A", A2 = "G",
                   OR = c(1, 2, 0, -1), P = 0.1)
  out <- standardize_sumstats(df)
  expect_equal(attr(out, "effect_from"), "OR")
  expect_equal(out$BETA, log(c(1, 2)))
  expect_false("OR" %in% names(out))
})

test_that("Z only and LOG10P are handled", {
  df <- data.frame(SNP = paste0("rs", 1:3), A1 = "a", A2 = "c",
                   Z = c(-2, 0.5, 3), LOG10P = c(1, 2, 3))
  out <- standardize_sumstats(df)
  expect_equal(attr(out, "effect_from"), "Z")
  expect_equal(out$BETA, c(-2, 0.5, 3))
  expect_equal(out$P, c(0.1, 0.01, 0.001))
  expect_equal(unique(c(out$A1, out$A2)), c("A", "C"))
})

test_that("case/control counts give effective N, or N with use_neff = FALSE", {
  df <- data.frame(SNP = "rs1", A1 = "A", A2 = "G", BETA = 0.1, P = 0.2,
                   N_CASE = 1000, N_CONTROL = 3000)
  out <- standardize_sumstats(df)
  expect_equal(out$N, 4 / (1 / 1000 + 1 / 3000))
  expect_equal(attr(out, "n_type"), "Neff")

  out2 <- standardize_sumstats(df, use_neff = FALSE)
  expect_equal(out2$N, 4000)
  expect_equal(attr(out2, "n_type"), "N")

  half <- data.frame(SNP = "rs1", A1 = "A", A2 = "G", BETA = 0.1, P = 0.2,
                     N_EFF_HALF = 500)
  expect_equal(standardize_sumstats(half)$N, 1000)
})

test_that("user N fills a missing sample size; none is reported", {
  df <- data.frame(SNP = "rs1", A1 = "A", A2 = "G", BETA = 0.1, P = 0.2)
  expect_equal(standardize_sumstats(df, N = 5000)$N, 5000)
  expect_equal(attr(standardize_sumstats(df, N = 5000), "n_type"), "user")
  expect_equal(attr(standardize_sumstats(df), "n_type"), "none")
  expect_error(standardize_sumstats(df, N = -1), "positive")
  expect_error(standardize_sumstats(df, N = c(1, 2)), "single")
})

test_that("CHR:BP IDs are built when SNP is missing", {
  df <- data.frame(CHR = c("chr1", "2"), BP = c(12345, 678), A1 = "A",
                   A2 = "G", BETA = 0.1, P = 0.5)
  expect_warning(out <- standardize_sumstats(df), "CHR:BP")
  expect_equal(out$SNP, c("1:12345", "2:678"))
  expect_error(standardize_sumstats(df[, -1]), "No SNP column")
})

test_that("invalid P, alleles and frequencies are cleaned", {
  df <- data.frame(SNP = c("rs1", "rs2", "rs3", "rs4", "", "rs6"),
                   A1 = c("A", "A", "AT", "A", "A", "C"),
                   A2 = c("G", "A", "G", "G", "G", "T"),
                   BETA = 0.1, P = c(0.1, 0.1, 0.1, 1.5, 0.1, 0),
                   FRQ = c(0.9, 0.5, 0.5, 0.5, 0.5, 1.2))
  out <- standardize_sumstats(df)
  expect_equal(out$SNP, c("rs1", "rs6"))
  expect_equal(out$MAF, c(0.1, NA))
  expect_equal(out$P[2], .Machine$double.xmin)

  keep_indel <- standardize_sumstats(df, snps_only = FALSE)
  expect_true("rs3" %in% keep_indel$SNP)
})

test_that("verbose output and argument checks", {
  df <- data.frame(SNP = "rs1", A1 = "A", A2 = "G", BETA = 0.1, P = 0)
  expect_output(suppressMessages(standardize_sumstats(df, verbose = TRUE)),
                "Effect taken from")
  expect_message(capture.output(standardize_sumstats(df, verbose = TRUE)),
                 "set to")
  expect_error(standardize_sumstats(1:3), "data.frame")
  expect_error(standardize_sumstats(data.frame(SNP = "rs1", A1 = "A",
                                               A2 = "G", BETA = 1)),
               "No P")
  expect_error(standardize_sumstats(data.frame(SNP = "rs1", A1 = "A",
                                               A2 = "G", P = 0.1)),
               "No effect")
})

test_that("input table is not modified by reference", {
  df <- data.table::data.table(SNP = "rs1", A1 = "a", A2 = "g", BETA = 0.1,
                               P = 0.2)
  standardize_sumstats(df)
  expect_equal(df$A1, "a")
})

test_that("half-Neff columns are detected from case/control counts", {
  base <- data.frame(SNP = paste0("rs", 1:3), A1 = "A", A2 = "G", BETA = 0.1,
                     P = 0.2, N_CASE = 1000, N_CONTROL = 3000)
  expected <- 4 / (1 / 1000 + 1 / 3000)

  half <- transform(base, N_EFF = expected / 2)     # PGC3 SCZ "NEFF"
  expect_warning(out <- standardize_sumstats(half), "treated as half")
  expect_equal(out$N, rep(expected, 3))
  expect_match(attr(out, "notes"), "half")
  expect_equal(standardize_sumstats(half, check_neff = FALSE)$N,
               rep(expected / 2, 3))

  full <- transform(base, N_EFF = expected)         # PGC-MDD2025 "NEFF"
  expect_no_warning(out_full <- standardize_sumstats(full))
  expect_equal(out_full$N, rep(expected, 3))

  not_half <- transform(base, N_EFF_HALF = expected)  # mislabelled
  expect_warning(out_nh <- standardize_sumstats(not_half), "not doubled")
  expect_equal(out_nh$N, rep(expected, 3))
})

test_that("user and header case/control counts give effective N", {
  df <- data.frame(SNP = "rs1", A1 = "A", A2 = "G", BETA = 0.1, P = 0.2,
                   N = 100000)
  out <- standardize_sumstats(df, n_case = 5000, n_control = 95000)
  expect_equal(out$N, 19000)
  expect_equal(attr(out, "n_type"), "Neff")
  expect_error(standardize_sumstats(df, n_case = 5000), "both")
  expect_error(standardize_sumstats(df, n_case = -1, n_control = 2),
               "positive")

  hc <- data.frame(SNP = "rs1", A1 = "A", A2 = "G", OR = 1.1, P = 0.2)
  attr(hc, "header_counts") <- c(N_CASE = 1000, N_CONTROL = 3000)
  expect_equal(standardize_sumstats(hc)$N, 4 / (1 / 1000 + 1 / 3000))
})

test_that("n_filter drops variants with low per-SNP N", {
  df <- data.frame(SNP = paste0("rs", 1:10), A1 = "A", A2 = "G", BETA = 0.1,
                   P = 0.2, N = c(rep(1000, 9), 100))
  out <- standardize_sumstats(df, n_filter = 1 / 1.5)
  expect_equal(nrow(out), 9)
  expect_equal(tail(attr(out, "qc_log")$step, 1), "low per-SNP N")
  expect_error(standardize_sumstats(df, n_filter = 2), "n_filter")
})

test_that("ID and chromosome clean-up", {
  df <- data.frame(SNP = c("rs1,rs99", "rs2;rs3"), CHR = c("chr1", "CHR2"),
                   A1 = "A", A2 = "G", BETA = 0.1, P = 0.2)
  out <- standardize_sumstats(df)
  expect_equal(out$SNP, c("rs1", "rs2"))
  expect_equal(out$CHR, c("1", "2"))

  bad <- data.frame(SNP = c("chr1_10352_T_TA", "1_15211_g_t"), A1 = "A",
                    A2 = "G", BETA = 0.1, P = 0.2)
  expect_warning(standardize_sumstats(bad), "not rsIDs")
})

test_that("effect falls back row by row: BETA, then log(OR), then Z", {
  df <- data.frame(SNP = paste0("rs", 1:3), A1 = "A", A2 = "G",
                   BETA = c(0.5, NA, NA), OR = c(NA, exp(0.2), NA),
                   Z = c(1, 2, -3), P = 0.1)
  out <- standardize_sumstats(df)
  expect_equal(out$BETA, c(0.5, 0.2, -3))
  expect_equal(attr(out, "effect_from"), "BETA")
})

test_that("SAIGE format is recorded on the cleaned table", {
  out <- standardize_sumstats(read_sumstats(ext("trait5_saige.txt")))
  expect_equal(attr(out, "format"), "SAIGE")
  expect_equal(attr(out, "n_type"), "N")
})
