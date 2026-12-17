test_that("built-in dictionary is valid and covers every role", {
  d <- gsem_dictionary()
  expect_s3_class(d, "data.frame")
  expect_named(d, c("standard", "alias", "priority"))
  expect_false(anyDuplicated(d$alias) > 0)
  expect_setequal(unique(d$standard), c(autoGSEM:::.standard_cols, "IGNORE"))
  expect_true(all(d$alias == normalize_colname(d$alias)))
})

test_that("add_aliases appends, prepends and rejects clashes", {
  d <- add_aliases(gsem_dictionary(), "p", c("P_meta", "pvalue_gc"))
  p <- d[d$standard == "P", ]
  expect_equal(tail(p$alias, 2), c("p_meta", "pvalue_gc"))
  expect_equal(p$priority, seq_len(nrow(p)))

  d2 <- add_aliases(gsem_dictionary(), "SNP", "my_id", position = "start")
  expect_equal(d2$alias[d2$standard == "SNP"][1], "my_id")

  # already present for the same role -> unchanged
  expect_identical(add_aliases(gsem_dictionary(), "SNP", "rsid"),
                   gsem_dictionary())
  expect_error(add_aliases(gsem_dictionary(), "SNP", "beta"), "another role")
  expect_error(add_aliases(gsem_dictionary(), "FOO", "x"), "must be one of")
  d3 <- add_aliases(gsem_dictionary(), "ignore", "pval_het_meta")
  expect_true("pval_het_meta" %in% d3$alias[d3$standard == "IGNORE"])
})

test_that("read_dictionary appends to or replaces the built-in one", {
  f <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(standard = c("snp", "P", "P"),
                              alias = c("rsid_b37", "pmeta", "p_gc")),
                   f, row.names = FALSE)
  d <- read_dictionary(f)
  expect_true(all(c("rsid_b37", "pmeta", "p_gc") %in% d$alias))
  expect_gt(nrow(d), 50)

  d_only <- read_dictionary(f, append = FALSE)
  expect_equal(nrow(d_only), 3)
  expect_equal(d_only$priority[d_only$standard == "P"], 1:2)

  bad <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(role = "SNP", name = "x"), bad, row.names = FALSE)
  expect_error(read_dictionary(bad), "must have columns")
})

test_that("validate_dictionary catches malformed dictionaries", {
  v <- autoGSEM:::validate_dictionary
  expect_error(v(list(a = 1)), "data.frame")
  expect_error(v(data.frame(standard = "XYZ", alias = "x")), "Unknown")
  expect_error(v(data.frame(standard = c("SNP", "P"), alias = c("x", "x"))),
               "more than once")
})
