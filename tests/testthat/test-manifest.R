test_that("gsem_sources lists every profile", {
  src <- gsem_sources()
  expect_s3_class(src, "data.frame")
  expect_true(all(c("FinnGen", "SAIGE_BBJ", "PGC_daner", "Pan_UKB") %in%
                    src$source))
  expect_false(anyDuplicated(src$source) > 0)
  expect_error(autoGSEM:::get_source("nope"), "Unknown source")
})

test_that("source_col_map handles alternatives, regex and population", {
  cm <- source_col_map("PGC_daner",
                       c("CHR", "SNP", "BP", "A1", "A2", "FRQ_A_100",
                         "FRQ_U_200", "INFO", "OR", "SE", "P", "Neff"))
  expect_equal(cm[["FRQ"]], "FRQ_U_200")
  expect_equal(cm[["N_EFF_HALF"]], "Neff")
  expect_false("N_CASE" %in% names(cm))

  pan <- source_col_map("Pan_UKB", c("chr", "pos", "ref", "alt", "beta_EAS",
                                     "se_EAS", "neglog10_pval_EAS", "af_EAS"),
                        population = "EAS")
  expect_equal(pan[["BETA"]], "beta_EAS")
  expect_equal(pan[["FRQ"]], "af_EAS")
})

test_that("match_source returns NA and scores", {
  expect_true(is.na(match_source(c("rsid", "a1", "a2", "beta", "p"))))
  fg <- match_source(data.frame(chrom = 1, pos = 1, ref = 1, alt = 1,
                                rsids = 1, pval = 1, mlogp = 1, beta = 1,
                                sebeta = 1, af_alt = 1))
  expect_equal(as.character(fg), "FinnGen")
  expect_true(all(c("FinnGen", "KoGES_PheWeb") %in% names(attr(fg, "scores"))))
})

test_that("make_manifest pre-fills a row per file with status", {
  man <- make_manifest(ext(), verbose = FALSE)
  expect_equal(nrow(man), 5)
  expect_true(all(autoGSEM:::.manifest_cols %in% names(man)))
  expect_equal(man$source, c(NA, "METAL", "GWAS_SSF", "PGC_daner",
                             "SAIGE_BBJ"))
  expect_equal(man$status[4], "OK")
  expect_match(man$status[1], "source not recognised")
  expect_match(man$status[1], "total N only")
  expect_equal(man$status[2:4], rep("OK", 3))
  expect_equal(man$trait_type[2:3], rep("continuous", 2))
  expect_match(man$notes[2], "guessed as continuous")
  expect_match(man$status[5], "n_case \\+ n_control")
  expect_equal(man$col_a1[5], "Allele2")
  expect_equal(man$col_a2[5], "Allele1")
  expect_match(man$notes[5], "Allele2 is the effect allele")
  expect_equal(man$trait_type[c(1, 4, 5)], rep("binary", 3))
})

test_that("make_manifest flags missing N, keywords, IDs and header counts", {
  d <- tempfile("mf_")
  dir.create(d)
  # no N, keyword-matched P, non-rsID IDs
  utils::write.table(data.frame(rsid = c("chr1_1_A_G", "chr1_2_C_T"),
                                effect_allele = "A", other_allele = "G",
                                beta = 0.1, pval_meta = 0.2),
                     file.path(d, "a.tsv"), sep = "\t", quote = FALSE,
                     row.names = FALSE)
  # daner without Nca/Nco: counts from FRQ_A_/FRQ_U_
  utils::write.table(data.frame(CHR = 1, SNP = "rs1", BP = 1, A1 = "A",
                                A2 = "G", FRQ_A_300 = 0.1, FRQ_U_700 = 0.1,
                                INFO = 1, OR = 1.1, SE = 0.1, P = 0.2),
                     file.path(d, "b.tsv"), sep = "\t", quote = FALSE,
                     row.names = FALSE)
  # no SNP column
  utils::write.table(data.frame(CHR = 1, BP = 1, A1 = "A", A2 = "G",
                                BETA = 0.1, P = 0.2, N = 100),
                     file.path(d, "c.tsv"), sep = "\t", quote = FALSE,
                     row.names = FALSE)
  # unreadable (empty) file
  file.create(file.path(d, "d.tsv"))

  expect_message(man <- make_manifest(d), "to check")
  expect_match(man$status[1], "no sample size: fill N")
  expect_match(man$status[1], "keyword match P=pval_meta")
  expect_match(man$status[1], "not rsIDs")
  expect_equal(c(man$n_case[2], man$n_control[2]), c(300, 700))
  expect_match(man$notes[2], "FRQ_A_")
  expect_match(man$status[3], "no SNP column")
  expect_equal(man$trait_type[3], "continuous")
  expect_match(man$status[1], "fill rsid_ref")
  expect_match(man$status[4], "could not be read")

  binary_no_n <- make_manifest(file.path(d, "a.tsv"), verbose = FALSE,
                               population = "EUR")
  expect_equal(binary_no_n$population, "EUR")
})

test_that("make_manifest writes csv and xlsx and refuses to overwrite", {
  f <- tempfile(fileext = ".csv")
  expect_message(make_manifest(ext(), file = f), "written")
  expect_true(file.exists(f))
  expect_error(make_manifest(ext(), file = f), "overwrite")
  expect_error(make_manifest(ext(), trait.names = "x"), "one name per file")

  skip_if_not_installed("writexl")
  skip_if_not_installed("readxl")
  x <- tempfile(fileext = ".xlsx")
  make_manifest(ext(), file = x, verbose = FALSE)
  m <- read_manifest(x)
  expect_equal(nrow(m), 5)
  expect_equal(m$col_a1[5], "Allele2")
  expect_type(m$n_filter, "double")
})

test_that("read_manifest validates and fills defaults", {
  f <- ext("trait2_metal.tsv")
  m <- read_manifest(data.frame(file = c(f, f), trait = c("a", NA),
                                include = c("yes", ""), N = c("85,000", NA)))
  expect_equal(m$trait, c("a", "trait2_metal"))
  expect_equal(m$include, c(TRUE, TRUE))
  expect_equal(m$N, c(85000, NA))
  expect_true(all(autoGSEM:::.manifest_cols %in% names(m)))

  expect_equal(nrow(read_manifest(data.frame(file = c(f, f),
                                             trait = c("a", "b"),
                                             include = c(TRUE, FALSE)))), 1)
  csv <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(file = f, trait_type = "Binary"), csv,
                   row.names = FALSE)
  expect_equal(read_manifest(csv)$trait_type, "binary")

  bad <- function(...) read_manifest(data.frame(file = f, ...))
  expect_error(read_manifest(data.frame(path = f)), "`file` column")
  expect_error(bad(include = "maybe"), "include")
  expect_error(bad(N = "lots"), "numeric")
  expect_error(bad(trait_type = "ordinal"), "binary or continuous")
  expect_error(bad(source = "MyBank"), "Unknown source")
  expect_error(bad(n_case = 10), "both n_case and n_control")
  expect_error(read_manifest(data.frame(file = c(f, f), trait = "x")),
               "Duplicated trait")
  expect_error(read_manifest("no_such_manifest.csv"), "not found")
  expect_error(read_manifest(1), "file path or a data.frame")
})

test_that("prepare_from_manifest uses explicit columns or source profiles", {
  man <- make_manifest(ext(), verbose = FALSE)
  man$n_case[5] <- 5000
  man$n_control[5] <- 95000
  man$pop_prev[4] <- 0.01
  out <- tempfile("pfm_")
  expect_message(prep <- prepare_from_manifest(man, out_dir = out),
                 "\\[1/5\\]")
  expect_equal(prep$n_type, c("N", "N", "N", "Neff", "Neff"))
  expect_equal(prep$median_N[5], 19000)
  expect_equal(prep$sample_prev, c(NA, NA, NA, 0.5, 0.5))
  expect_equal(prep$pop_prev, c(NA, NA, NA, 0.01, NA))
  expect_equal(prep$format[5], "")          # explicit columns: no preset
  expect_true(file.exists(file.path(out, "manifest.tsv")))

  # explicit columns win: flip SAIGE alleles back on purpose
  flip <- man[5, ]
  flip$col_a1 <- "Allele1"
  flip$col_a2 <- "Allele2"
  p2 <- prepare_from_manifest(flip, out_dir = tempfile(), verbose = FALSE)
  clean <- utils::read.table(p2$clean_file, header = TRUE)
  raw <- read_sumstats(ext("trait5_saige.txt"), format = "none")
  expect_equal(clean$A1[1], toupper(raw$A1[raw$SNP == clean$SNP[1]]))

  # no col_* columns: source profile or matching at run time
  minimal <- data.frame(file = ext(c("trait5_saige.txt", "trait2_metal.tsv",
                                     "trait1_plink2.glm.logistic")),
                        source = c("SAIGE_BBJ", NA, NA))
  p3 <- prepare_from_manifest(minimal, out_dir = tempfile(), verbose = FALSE)
  expect_equal(p3$format, c("SAIGE", "METAL", ""))
  expect_match(p3$columns[1], "A1=Allele2")
})

test_that("prepare_from_manifest checks rows and files", {
  expect_error(prepare_from_manifest(data.frame(file = ext("trait2_metal.tsv"),
                                                include = FALSE)),
               "No rows")
  expect_error(prepare_from_manifest(data.frame(file = "missing.tsv")),
               "not found")
})

test_that("gsem_pipeline runs from a manifest", {
  local_mocked_bindings(get_gsem_fun = mock_gsem)
  hm3 <- tempfile(fileext = ".snplist")
  writeLines("SNP\tA1\tA2", hm3)
  ld <- make_ld_dir()
  man <- make_manifest(ext(), verbose = FALSE)
  man$n_case[5] <- 5000
  man$n_control[5] <- 95000
  man$pop_prev[4] <- 0.01
  res <- gsem_pipeline(manifest = man, hm3 = hm3, ld = ld, wld = ld,
                       out_dir = tempfile(), verbose = FALSE)
  expect_s3_class(res, "gsem_pipeline")
  expect_equal(nrow(res$h2), 5)
  expect_equal(res$manifest$pop_prev[4], 0.01)

  expect_error(gsem_pipeline(hm3 = hm3, ld = ld, wld = ld), "either")
  expect_error(gsem_pipeline(ext(), manifest = man, hm3 = hm3, ld = ld,
                             wld = ld), "either")
})

test_that("make_manifest reports ambiguous, missing and binary-without-N files", {
  d <- tempfile("mf2_")
  dir.create(d)
  utils::write.table(data.frame(snp = "rs1", a1 = "A", beta_eur = 0.1,
                                beta_eas = 0.2, p = 0.3),
                     file.path(d, "amb.tsv"), sep = "\t", quote = FALSE,
                     row.names = FALSE)
  utils::write.table(data.frame(`#chrom` = 1, pos = 1, ref = "A", alt = "G",
                                rsids = "rs1", pval = 0.1, mlogp = 1,
                                beta = 0.1, sebeta = 0.1, af_alt = 0.2,
                                check.names = FALSE),
                     file.path(d, "finngen.tsv"), sep = "\t", quote = FALSE,
                     row.names = FALSE)
  man <- make_manifest(d, verbose = FALSE)
  expect_match(man$status[1], "Several columns look like BETA")
  expect_match(man$status[1], "missing A2")
  expect_equal(man$source[2], "FinnGen")
  expect_match(man$status[2], "fill n_case \\+ n_control")
  expect_match(man$notes[2], "FinnGen manifest")
})

test_that("TPMI binary and quantitative files both match TPMI_SAIGE", {
  bin <- c("MarkerID", "CHR", "POS", "Allele1", "Allele2", "AF_ctrl",
           "imputationInfo", "BETA", "SE", "p.value", "N_case", "N_ctrl", "QC")
  qt <- c("CHR", "POS", "MarkerID", "Allele1", "Allele2", "AC_Allele2",
          "AF_Allele2", "imputationInfo", "N", "BETA", "SE", "Tstat", "var",
          "p.value")
  expect_equal(as.character(match_source(bin)), "TPMI_SAIGE")
  expect_equal(as.character(match_source(qt)), "TPMI_SAIGE")
  cm <- source_col_map("TPMI_SAIGE", qt)
  expect_equal(unname(cm[c("A1", "A2", "FRQ", "N")]),
               c("Allele2", "Allele1", "AF_Allele2", "N"))

  d <- tempfile("tpmi_")
  dir.create(d)
  mk <- function(h, f) {
    x <- as.data.frame(stats::setNames(rep(list("1"), length(h)), h),
                       check.names = FALSE)
    x$MarkerID <- "chr1_10352_T_TA"
    utils::write.table(x, file.path(d, f), sep = "\t", quote = FALSE,
                       row.names = FALSE)
  }
  mk(bin, "250.2.saige.txt")
  mk(qt, "BMI.saige.txt")
  man <- make_manifest(d, verbose = FALSE)
  expect_equal(man$trait, c("250.2", "BMI"))
  expect_equal(man$source, rep("TPMI_SAIGE", 2))
  expect_equal(man$trait_type, c("binary", "continuous"))
  expect_match(man$status, "fill rsid_ref")
})
