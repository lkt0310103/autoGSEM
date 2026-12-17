test_that("list_sumstats finds example files and skips outputs", {
  f <- list_sumstats(ext())
  expect_length(f, 5)
  expect_true(all(file.exists(f)))

  d <- tempfile("dir_")
  dir.create(d)
  file.create(file.path(d, c("a.txt", "a_clean.tsv", "a.sumstats.gz",
                             "manifest.tsv", "notes.docx", "x_munge.log")))
  expect_equal(basename(list_sumstats(d)), "a.txt")
  expect_error(list_sumstats(file.path(d, "nope")), "not found")
})

test_that("read_sumstats renames to standard columns and keeps colmap", {
  ss <- read_sumstats(ext("trait2_metal.tsv"))
  expect_s3_class(ss, "data.table")
  expect_named(ss, c("SNP", "A1", "A2", "BETA", "SE", "P", "N", "FRQ"))
  expect_equal(nrow(ss), 400)
  expect_s3_class(attr(ss, "colmap"), "gsem_colmap")
  expect_output(read_sumstats(ext("trait2_metal.tsv"), nrows = 5,
                              verbose = TRUE), "trait2_metal.tsv")
})

test_that("read_sumstats handles csv, nrows and errors", {
  f <- write_tmp(toy_sumstats(10), ext = ".csv", sep = ",")
  ss <- read_sumstats(f, nrows = 3)
  expect_equal(nrow(ss), 3)
  expect_error(read_sumstats("does_not_exist.txt"), "not found")

  f2 <- write_tmp(toy_sumstats()[, c("rsid", "beta", "p")])
  expect_error(read_sumstats(f2), "Required column")
})

test_that("read_sumstats reads gzip files when R.utils is available", {
  skip_if_not_installed("R.utils")
  f <- tempfile(fileext = ".txt.gz")
  con <- gzfile(f, "w")
  utils::write.table(toy_sumstats(), con, sep = "\t", quote = FALSE,
                     row.names = FALSE)
  close(con)
  expect_equal(nrow(read_sumstats(f)), 5)
})

test_that("## preamble, character(0) line and #NA are handled", {
  f <- tempfile(fileext = ".tsv")
  writeLines(c("##fileformat=PGC", "##A1 is the effect allele", "character(0)",
               "#CHROM\tPOS\tID\tA1\tA2\tBETA\tSE\tPVAL",
               "1\t100\trs1\tA\tG\t0.1\t0.01\t0.5",
               "1\t200\t#NA\tC\tT\t0.2\t0.01\t0.4"), f)
  ss <- read_sumstats(f)
  expect_equal(nrow(ss), 2)
  expect_named(ss, c("SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P"))
  expect_true(is.na(ss$SNP[2]))
  expect_equal(autoGSEM:::count_preamble(f), 3L)

  empty <- tempfile()
  writeLines(c("##only", ""), empty)
  expect_equal(autoGSEM:::count_preamble(empty), 0L)
})

test_that("PGC daner header counts are kept when there are no count columns", {
  ss <- read_sumstats(ext("trait4_pgc.txt"))
  expect_null(attr(ss, "header_counts"))       # has Nca/Nco columns
  df <- data.frame(SNP = "rs1", A1 = "A", A2 = "G", FRQ_A_3000 = 0.1,
                   FRQ_U_5000 = 0.1, OR = 1.1, SE = 0.1, P = 0.3,
                   check.names = FALSE)
  ss2 <- read_sumstats(write_tmp(df))
  expect_equal(attr(ss2, "header_counts"), c(N_CASE = 3000, N_CONTROL = 5000))
  expect_null(autoGSEM:::header_counts(c("FRQ_A_1", "FRQ_A_2", "FRQ_U_3")))
})

test_that("population and format are passed on; zst gives a clear error", {
  df <- data.frame(chr = 1, pos = 1:2, ref = "A", alt = "G", beta_EUR = 0.1,
                   se_EUR = 0.01, neglog10_pval_EUR = 2, beta_AFR = 0.2)
  ss <- read_sumstats(write_tmp(df), population = "EUR")
  expect_named(ss, c("CHR", "BP", "A1", "A2", "BETA", "SE", "LOG10P"))

  sa <- data.frame(SNPID = "rs1", Allele1 = "A", Allele2 = "G", BETA = 0.1,
                   SE = 0.01, p.value = 0.5, imputationInfo = 1)
  expect_equal(read_sumstats(write_tmp(sa))$A1, "G")
  expect_equal(read_sumstats(write_tmp(sa), format = "none")$A1, "A")

  z <- tempfile(fileext = ".tsv.zst")
  file.create(z)
  expect_error(read_sumstats(z), "decompress")
})

test_that("bgzip files are read through a .gz alias", {
  skip_if_not_installed("R.utils")
  f <- tempfile(fileext = ".tsv.bgz")
  con <- gzfile(f, "w")
  utils::write.table(toy_sumstats(), con, sep = "\t", quote = FALSE,
                     row.names = FALSE)
  close(con)
  expect_match(autoGSEM:::fread_path(f), "\\.gz$")
  expect_equal(nrow(read_sumstats(f)), 5)
})
