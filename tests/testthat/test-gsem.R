test_that("vech_index matches GenomicSEM's ordering of V", {
  idx <- autoGSEM:::vech_index(3)
  expect_equal(diag(idx), c(1L, 4L, 6L))
  expect_equal(idx[2, 1], 2L)
  expect_equal(idx[1, 2], 2L)
  expect_equal(idx[3, 2], 5L)
  # same order as GenomicSEM: SE[lower.tri(SE, diag = TRUE)] <- sqrt(diag(V))
  m <- matrix(0, 3, 3)
  m[lower.tri(m, diag = TRUE)] <- 1:6
  expect_equal(idx[lower.tri(idx, diag = TRUE)], m[lower.tri(m, diag = TRUE)])
})

test_that("extract_h2 returns h2, SE, Z, P and intercept", {
  x <- fake_ldsc_output(3)
  h2 <- extract_h2(x)
  expect_equal(h2$trait, c("T1", "T2", "T3"))
  expect_equal(h2$h2, diag(x$S))
  expect_equal(h2$h2_se, sqrt(diag(x$V))[c(1, 4, 6)])
  expect_equal(h2$h2_z, h2$h2 / h2$h2_se)
  expect_equal(h2$intercept, rep(1.02, 3))
  expect_equal(extract_h2(x, c("a", "b", "c"))$trait, c("a", "b", "c"))

  x$I <- NULL
  colnames(x$S) <- NULL
  h <- extract_h2(x)
  expect_false("intercept" %in% names(h))
  expect_equal(h$trait, paste0("trait", 1:3))
})

test_that("extract_rg gives long and matrix formats", {
  x <- fake_ldsc_output(3)
  rg <- extract_rg(x)
  expect_equal(nrow(rg), 3)
  expect_equal(rg$trait1, c("T1", "T1", "T2"))
  expect_equal(rg$trait2, c("T2", "T3", "T3"))
  expect_equal(rg$rg, rep(0.3, 3))
  expect_equal(rg$rg_se, sqrt(diag(x$V_Stand))[c(2, 3, 5)])

  m <- extract_rg(x, format = "matrix")
  expect_equal(dim(m), c(3, 3))
  expect_equal(unname(diag(m)), rep(1, 3))
  expect_equal(dim(attr(m, "se")), c(3, 3))
})

test_that("extract_rg falls back to cov2cor without standardised output", {
  x <- fake_ldsc_output(2, stand = FALSE)
  expect_warning(rg <- extract_rg(x), "stand = TRUE")
  expect_equal(rg$rg, 0.3)
  expect_true(is.na(rg$rg_se))
})

test_that("extract functions validate input", {
  expect_error(extract_h2(list(a = 1)), "ldsc\\(\\) output")
  x <- fake_ldsc_output(3)
  x$V <- diag(2)
  expect_error(extract_h2(x), "Dimensions")
  expect_error(extract_h2(fake_ldsc_output(2), c("a", "b", "c")), "2 names")
  one <- fake_ldsc_output(1)
  expect_error(extract_rg(one), "at least two")
})

# ---- wrappers, with GenomicSEM replaced by mocks -------------------------

test_that("get_gsem_fun explains how to install GenomicSEM", {
  skip_if(requireNamespace("GenomicSEM", quietly = TRUE))
  expect_error(autoGSEM:::get_gsem_fun("munge"), "install_github")
})

test_that("run_munge calls munge in out_dir and returns munged paths", {
  local_mocked_bindings(get_gsem_fun = mock_gsem)
  out <- tempfile("out_")
  man <- prepare_sumstats(ext(), out_dir = out, verbose = FALSE)
  hm3 <- tempfile(fileext = ".snplist")
  writeLines("SNP\tA1\tA2", hm3)
  wd <- getwd()
  munged <- run_munge(man, hm3 = hm3, out_dir = out)
  expect_equal(getwd(), wd)
  expect_equal(names(munged), man$trait)
  expect_true(all(file.exists(munged)))
  expect_true(file.exists(file.path(out, "autoGSEM_munge.log")))

  # plain file vector
  m2 <- run_munge(man$clean_file[1:2], hm3 = hm3, out_dir = out)
  expect_equal(names(m2), c("trait1_plink2_clean", "trait2_metal_clean"))
})

test_that("run_munge validates inputs", {
  local_mocked_bindings(get_gsem_fun = mock_gsem)
  hm3 <- tempfile()
  writeLines("SNP", hm3)
  f <- write_tmp(toy_sumstats())
  expect_error(run_munge(data.frame(a = 1), hm3), "manifest")
  expect_error(run_munge(f, hm3, trait.names = c("a", "b")), "one name")
  expect_error(run_munge(f, hm3, N = c(1, 2)), "one value")
  expect_error(run_munge("nope.tsv", hm3), "not found")
  expect_error(run_munge(f, "nope.snplist"), "HapMap3")
  man <- data.frame(trait = "x", clean_file = f, n_type = "none")
  expect_error(run_munge(man, hm3), "No sample size for: x")

  bad_munge <- function(name) function(...) invisible(NULL)
  local_mocked_bindings(get_gsem_fun = bad_munge)
  expect_error(run_munge(f, hm3, out_dir = tempfile()), "did not produce")
})

test_that("run_ldsc returns a gsem_ldsc object with h2 and rg", {
  local_mocked_bindings(get_gsem_fun = mock_gsem)
  ld <- make_ld_dir()
  munged <- c(A = write_tmp(data.frame(x = 1)), B = write_tmp(data.frame(x = 1)))
  res <- run_ldsc(munged, ld = ld, wld = ld, out_dir = tempfile())
  expect_s3_class(res, "gsem_ldsc")
  expect_equal(res$trait.names, c("A", "B"))
  expect_equal(res$h2$trait, c("A", "B"))
  expect_equal(nrow(res$rg), 1)
  expect_output(print(res), "Genetic correlations")

  single <- run_ldsc(munged[1], ld = ld, wld = ld, out_dir = tempfile())
  expect_null(single$rg)
  expect_output(print(single), "SNP heritability")

  unnamed <- run_ldsc(unname(munged), ld = ld, wld = ld, out_dir = tempfile())
  expect_equal(unnamed$trait.names, trait_names_from_files(munged))
})

test_that("run_ldsc validates prevalences and folders", {
  local_mocked_bindings(get_gsem_fun = mock_gsem)
  ld <- make_ld_dir()
  m <- c(write_tmp(data.frame(x = 1)), write_tmp(data.frame(x = 1)))
  expect_error(run_ldsc(m, ld, ld, trait.names = "a"), "one name")
  expect_error(run_ldsc(m, ld, ld, sample.prev = 0.5), "one value per trait")
  expect_warning(run_ldsc(m, ld, ld, sample.prev = c(0.5, NA),
                          population.prev = c(NA, NA), out_dir = tempfile()),
                 "observed scale")
  expect_error(run_ldsc(c("nope.gz", "nope2.gz"), ld, ld), "not found")
  expect_error(run_ldsc(m, "no_dir", ld), "LD score folder")
  empty <- tempfile("ld_")
  dir.create(empty)
  expect_warning(run_ldsc(m, empty, empty, out_dir = tempfile()),
                 "1.l2.ldscore.gz")
})
