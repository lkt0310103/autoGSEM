test_that("normalize_colname unifies punctuation and case", {
  expect_equal(normalize_colname(c("#CHROM", "P-value", "P.value", " Allele 1 ",
                                   "LOG(OR)_SE")),
               c("chrom", "p_value", "p_value", "allele_1", "log_or_se"))
})

test_that("METAL header is detected from the dictionary", {
  cm <- detect_columns(c("MarkerName", "Allele1", "Allele2", "Freq1", "Effect",
                         "StdErr", "P-value", "Direction", "HetISq",
                         "HetPVal", "TotalSampleSize"))
  expect_s3_class(cm, "gsem_colmap")
  expect_equal(unclass(cm)[c("SNP", "A1", "A2", "BETA", "SE", "P", "N", "FRQ")],
               c(SNP = "MarkerName", A1 = "Allele1", A2 = "Allele2",
                 BETA = "Effect", SE = "StdErr", P = "P-value",
                 N = "TotalSampleSize", FRQ = "Freq1"))
  expect_true(all(attr(cm, "method") == "dictionary"))
  expect_setequal(attr(cm, "unused"), c("HetISq", "HetPVal"))
  expect_equal(attr(cm, "ignored"), "Direction")
  expect_equal(attr(cm, "format"), "METAL")
})

test_that("priority picks one column and records the rest", {
  # PLINK 2: A1 and ALT both match the A1 role; A1 has priority
  cm <- detect_columns(c("#CHROM", "POS", "ID", "REF", "ALT", "A1", "OR",
                         "LOG(OR)_SE", "P"))
  expect_equal(cm[["A1"]], "A1")
  expect_equal(cm[["A2"]], "REF")
  expect_equal(cm[["SNP"]], "ID")
  expect_equal(attr(cm, "duplicates")$A1, "ALT")
})

test_that("user col_map overrides the dictionary", {
  cm <- detect_columns(c("SNPID", "Allele1", "Allele2", "BETA", "SE", "p.value"),
                       col_map = c(a1 = "Allele2", A2 = "Allele1"))
  expect_equal(cm[["A1"]], "Allele2")
  expect_equal(cm[["A2"]], "Allele1")
  expect_equal(attr(cm, "method")[["A1"]], "user")
  expect_error(detect_columns("x", col_map = c("x")), "named")
  expect_error(detect_columns("x", col_map = c(FOO = "x")), "Unknown role")
  expect_error(detect_columns("x", col_map = c(SNP = "y")), "not found")
})

test_that("keyword rules fill gaps, respect exclusions and preferences", {
  cm <- detect_columns(c("rsid_hg19", "chr_b37", "a1", "a2", "beta_meta",
                         "se_meta", "pval_meta", "pval_het", "info_ukb",
                         "FRQ_A_3000", "FRQ_U_5000"))
  expect_equal(cm[["SNP"]], "rsid_hg19")
  expect_equal(cm[["BETA"]], "beta_meta")
  expect_equal(cm[["SE"]], "se_meta")
  expect_equal(cm[["P"]], "pval_meta")
  expect_equal(cm[["INFO"]], "info_ukb")
  expect_equal(cm[["FRQ"]], "FRQ_U_5000")
  expect_true(all(attr(cm, "method")[c("SNP", "BETA", "P")] == "keyword"))
  expect_true("pval_het" %in% attr(cm, "unused"))

  no_fuzzy <- detect_columns(c("rsid_hg19", "a1"), fuzzy = FALSE)
  expect_false("SNP" %in% names(no_fuzzy))
})

test_that("ambiguous keyword matches warn and are left unassigned", {
  expect_warning(cm <- detect_columns(c("snp", "a1", "a2", "beta_eur",
                                        "beta_eas", "p")),
                 "Several columns look like BETA")
  expect_false("BETA" %in% names(cm))
})

test_that("detect_columns accepts a data.frame and validates input", {
  cm <- detect_columns(toy_sumstats())
  expect_true(all(c("SNP", "A1", "A2", "BETA", "SE", "P", "N") %in% names(cm)))
  expect_error(detect_columns(character(0)), "empty")
})

test_that("print method shows roles, duplicates and unused columns", {
  cm <- detect_columns(c("ID", "A1", "ALT", "REF", "OR", "P", "TEST"))
  out <- capture.output(print(cm))
  expect_true(any(grepl("<gsem_colmap>", out)))
  expect_true(any(grepl("also matched A1", out)))
  expect_true(any(grepl("unused:.*TEST", out)))
  expect_output(detect_columns(c("snp", "a1"), verbose = TRUE), "gsem_colmap")
})

test_that("check_required reports what is missing", {
  ok <- detect_columns(c("rsid", "effect_allele", "other_allele", "beta", "p"))
  expect_length(check_required(ok), 0)

  chrbp <- detect_columns(c("chr", "pos", "a1", "a2", "z", "log10p"))
  expect_length(check_required(chrbp), 0)

  bad <- detect_columns(c("rsid", "a1", "beta"))
  expect_error(check_required(bad, file = "x/foo.txt"),
               "in foo.txt.*A2.*P \\(or LOG10P\\)")
  expect_equal(check_required(bad, error = FALSE),
               c("A2 (other allele)", "P (or LOG10P)"))
})

test_that("detect_format recognises SAIGE, METAL and BOLT-LMM", {
  expect_equal(detect_format(c("SNPID", "Allele1", "Allele2", "BETA",
                               "p.value", "AF_Allele2")), "SAIGE")
  expect_equal(detect_format(data.frame(MarkerName = 1, Allele1 = 1,
                                        Allele2 = 1, StdErr = 1)), "METAL")
  expect_equal(detect_format(c("SNP", "ALLELE1", "ALLELE0", "P_BOLT_LMM")),
               "BOLT_LMM")
  # Allele1/Allele2 alone is not enough to call SAIGE
  expect_true(is.na(detect_format(c("SNP", "Allele1", "Allele2", "BETA", "P"))))
})

test_that("format presets apply, can be forced, disabled or overridden", {
  h <- c("SNPID", "Allele1", "Allele2", "BETA", "SE", "p.value",
         "imputationInfo")
  cm <- detect_columns(h)
  expect_equal(cm[["A1"]], "Allele2")
  expect_equal(attr(cm, "method")[["A1"]], "format:SAIGE")
  expect_output(print(cm), "format: SAIGE")
  expect_output(print(cm), "Allele2 is the effect allele")

  expect_equal(detect_columns(h, format = "none")[["A1"]], "Allele1")
  forced <- detect_columns(c("SNP", "Allele1", "Allele2", "BETA", "P"),
                           format = "SAIGE")
  expect_equal(forced[["A1"]], "Allele2")
  user <- detect_columns(h, col_map = c(A1 = "Allele1", A2 = "Allele2"))
  expect_equal(user[["A1"]], "Allele1")
  expect_error(detect_columns(h, format = "PLINK9"), "must be")
})

test_that("IGNORE columns are never assigned, even by keywords", {
  cm <- detect_columns(c("MarkerName", "Allele1", "Allele2", "Effect",
                         "StdErr", "P.SE", "P.Neff", "QC"))
  expect_equal(cm[["P"]], "P.SE")
  expect_setequal(attr(cm, "ignored"), c("P.Neff", "QC"))
  expect_false("P.Neff" %in% cm)
  expect_output(print(cm), "ignored: P.Neff, QC")
})

test_that("SE_unadj / P_unadj outrank adjusted SE / P", {
  cm <- detect_columns(c("rsID", "Effect_allele", "Other_allele", "Beta", "SE",
                         "SE_unadj", "P", "P_unadj"))
  expect_equal(cm[["SE"]], "SE_unadj")
  expect_equal(cm[["P"]], "P_unadj")
})
