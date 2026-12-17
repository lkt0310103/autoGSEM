ref_df <- data.frame(CHR = c("chr1", "1", "1", "2"),
                     BP = c(100, 200, 200, 300),
                     SNP = c("rs100", "rs200a", "rs200b", "rs300"),
                     A1 = c("a", "C", "G", "T"), A2 = c("G", "T", "T", "C"))

test_that("read_rsid_ref reads data.frames, .bim and header files", {
  r <- read_rsid_ref(ref_df)
  expect_named(r, c("CHR", "BP", "SNP", "A1", "A2"))
  expect_equal(r$CHR, c("1", "1", "1", "2"))
  expect_equal(r$A1[1], "A")

  bim <- tempfile(fileext = ".bim")
  utils::write.table(data.frame(1, "rs1", 0, 12345, "A", "G"), bim,
                     sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = FALSE)
  rb <- read_rsid_ref(bim)
  expect_equal(rb$SNP, "rs1")
  expect_equal(rb$BP, 12345)

  hdr <- tempfile(fileext = ".tsv")
  utils::write.table(data.frame(chrom = "chr2", pos = 5, rsid = "rs5",
                                extra = 1),
                     hdr, sep = "\t", quote = FALSE, row.names = FALSE)
  rh <- read_rsid_ref(hdr)
  expect_named(rh, c("CHR", "BP", "SNP"))
  expect_equal(rh$CHR, "2")

  bad_bim <- tempfile(fileext = ".bim")
  writeLines("1\trs1\t0\t1", bad_bim)
  expect_error(read_rsid_ref(bad_bim), "6 columns")
  expect_error(read_rsid_ref(data.frame(CHR = 1, BP = 2)), "missing: SNP")
  expect_error(read_rsid_ref("nope.bim"), "not found")
  expect_error(read_rsid_ref(42), "path or a data.frame")
})

test_that("lookup_rsid matches position and allele pair in either order", {
  q <- data.frame(CHR = c("1", "1", "1", "2", "3"),
                  BP = c(100, 200, 200, 300, 1),
                  A1 = c("G", "G", "C", "A", "A"),
                  A2 = c("A", "T", "A", "G", "C"))
  ids <- autoGSEM:::lookup_rsid(q, read_rsid_ref(ref_df))
  expect_equal(ids, c("rs100", "rs200b", NA, NA, NA))

  no_alleles <- read_rsid_ref(ref_df[, 1:3])
  ids2 <- autoGSEM:::lookup_rsid(q, no_alleles)
  expect_equal(ids2[1:4], c("rs100", "rs200a", "rs200a", "rs300"))
})

test_that("standardize_sumstats maps non-rsID IDs with rsid_ref", {
  tpmi <- data.frame(SNP = c("chr1_100_A_G", "chr1_200_T_G", "chr1_999_A_G"),
                     CHR = "1", BP = c(100, 200, 999), A1 = c("G", "G", "G"),
                     A2 = c("A", "T", "A"), BETA = 0.1, P = 0.2)
  expect_no_warning(out <- standardize_sumstats(tpmi, rsid_ref = ref_df))
  expect_equal(out$SNP, c("rs100", "rs200b"))
  log <- attr(out, "qc_log")
  expect_equal(log$removed[log$step == "no rsID in reference"], 1)

  no_snp <- tpmi[, -1]
  expect_no_warning(out2 <- standardize_sumstats(no_snp, rsid_ref = ref_df))
  expect_equal(out2$SNP, c("rs100", "rs200b"))

  expect_error(standardize_sumstats(tpmi[, c("SNP", "A1", "A2", "BETA", "P")],
                                    rsid_ref = ref_df),
               "needs CHR and BP")
})

test_that("prepare_from_manifest uses rsid_ref and caches it", {
  d <- tempfile("rs_")
  dir.create(d)
  f <- file.path(d, "x.tsv")
  utils::write.table(data.frame(MarkerID = c("chr1_100_A_G", "chr2_300_C_T"),
                                CHR = c(1, 2), POS = c(100, 300),
                                Allele1 = c("A", "C"), Allele2 = c("G", "T"),
                                AF_Allele2 = 0.2, imputationInfo = 1,
                                N = 1000, BETA = 0.1, SE = 0.01,
                                p.value = 0.3),
                     f, sep = "\t", quote = FALSE, row.names = FALSE)
  ref <- file.path(d, "ref.tsv")
  utils::write.table(ref_df, ref, sep = "\t", quote = FALSE, row.names = FALSE)
  man <- make_manifest(c(f, f), trait.names = c("a", "b"), verbose = FALSE)
  man$rsid_ref <- ref
  expect_message(prep <- prepare_from_manifest(man, out_dir = tempfile()),
                 "reading rsID reference")
  clean <- utils::read.table(prep$clean_file[1], header = TRUE)
  expect_equal(clean$SNP, c("rs100", "rs300"))

  man$rsid_ref <- file.path(d, "missing.tsv")
  expect_error(prepare_from_manifest(man, out_dir = tempfile()),
               "rsid_ref file\\(s\\) not found")
})
