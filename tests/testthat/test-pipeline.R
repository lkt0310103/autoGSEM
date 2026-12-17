test_that("gsem_pipeline chains prepare, munge and ldsc", {
  local_mocked_bindings(get_gsem_fun = mock_gsem)
  out <- tempfile("pipe_")
  hm3 <- tempfile(fileext = ".snplist")
  writeLines("SNP\tA1\tA2", hm3)
  ld <- make_ld_dir()

  expect_message(
    res <- gsem_pipeline(ext(), hm3 = hm3, ld = ld, wld = ld, out_dir = out),
    "Give `population.prev`"
  )
  expect_s3_class(res, "gsem_pipeline")
  expect_equal(nrow(res$h2), 5)
  expect_equal(nrow(res$rg), 10)
  expect_true(file.exists(file.path(out, "h2.tsv")))
  expect_true(file.exists(file.path(out, "rg.tsv")))
  expect_output(print(res), "gsem_pipeline")

  expect_message(
    gsem_pipeline(ext(), hm3 = hm3, ld = ld, wld = ld, out_dir = out,
                  population.prev = c(NA, NA, NA, 0.01, NA), overwrite = TRUE),
    "sample.prev = 0.5 for effective-N trait\\(s\\): trait4_pgc"
  )
  expect_error(gsem_pipeline(ext(), hm3 = hm3, ld = ld, wld = ld,
                             out_dir = out, population.prev = 0.1,
                             overwrite = TRUE, verbose = FALSE),
               "one value per trait")

  # explicit prevalences, single trait, quiet
  res1 <- gsem_pipeline(ext("trait2_metal.tsv"), hm3 = hm3, ld = ld, wld = ld,
                        out_dir = tempfile(), sample.prev = NA,
                        population.prev = NA, verbose = FALSE)
  expect_null(res1$rg)
  expect_equal(nrow(res1$h2), 1)
})
