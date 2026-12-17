test_that("trait names are derived from file names", {
  expect_equal(trait_names_from_files(c("a/BMI_2018.txt.gz", "b/T2D.tsv",
                                        "c/x y.glm.logistic", "d/BMI_2018.csv")),
               c("BMI_2018", "T2D", "x_y", "BMI_2018_1"))
  expect_equal(trait_names_from_files(c("GWASsummary_T2D.auto.txt.gz",
                                        "250.2.saige.txt.gz")),
               c("GWASsummary_T2D", "250.2"))
})

test_that("prepare_sumstats processes a folder and writes a manifest", {
  out <- tempfile("prep_")
  expect_message(man <- prepare_sumstats(ext(), out_dir = out), "\\[1/5\\]")
  expect_equal(nrow(man), 5)
  expect_equal(man$trait, c("trait1_plink2", "trait2_metal",
                            "trait3_gwascatalog", "trait4_pgc",
                            "trait5_saige"))
  expect_equal(man$format, c("", "METAL", "", "", "SAIGE"))
  expect_equal(man$effect_from, c("OR", "BETA", "BETA", "OR", "BETA"))
  expect_equal(man$n_type, c("N", "N", "N", "Neff", "N"))
  expect_equal(man$sample_prev_hint, c(NA, NA, NA, 0.5, NA))
  expect_equal(man$median_N[4], 75000)
  expect_true(all(file.exists(man$clean_file)))
  expect_true(file.exists(file.path(out, "manifest.tsv")))

  # cleaned file uses names munge() reads unambiguously
  clean <- utils::read.table(man$clean_file[4], header = TRUE)
  expect_named(clean, c("SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P", "N",
                        "MAF", "INFO"))

  # rerun without overwrite fails, with overwrite works
  expect_error(prepare_sumstats(ext(), out_dir = out, verbose = FALSE),
               "overwrite")
  man2 <- prepare_sumstats(ext(), out_dir = out, overwrite = TRUE,
                           verbose = FALSE)
  expect_equal(man2$n_clean, man$n_clean)
})

test_that("file vectors, trait names, N and per-trait col_map work", {
  df <- toy_sumstats()
  df$n <- NULL
  f1 <- write_tmp(df)
  f2 <- write_tmp(toy_sumstats())
  out <- tempfile("prep_")
  man <- prepare_sumstats(c(f1, f2), out_dir = out, trait.names = c("A", "B"),
                          N = c(2000, NA),
                          col_map = list(A = c(A1 = "other_allele",
                                               A2 = "effect_allele")),
                          verbose = FALSE)
  expect_equal(man$n_type, c("user", "N"))
  expect_equal(man$median_N, c(2000, 1000))
  expect_match(man$columns[1], "A1=other_allele")
  expect_match(man$columns[2], "A1=effect_allele")

  # single col_map applied to all
  man_all <- prepare_sumstats(c(f1, f2), out_dir = tempfile(), N = c(1, NA),
                              col_map = c(SE = "se"), verbose = FALSE)
  expect_match(man_all$columns, "SE=se")
})

test_that("per-file case/control counts, population and notes", {
  out <- tempfile("prep_")
  man <- prepare_sumstats(ext(c("trait2_metal.tsv", "trait5_saige.txt")),
                          out_dir = out, n_case = c(NA, 5000),
                          n_control = c(NA, 95000), population = NA,
                          verbose = FALSE)
  expect_equal(man$n_type, c("N", "Neff"))
  expect_equal(man$median_N[2], 19000)
  expect_equal(man$sample_prev_hint, c(NA, 0.5))

  df <- toy_sumstats()
  df$rsid <- paste0("chr1_", seq_len(nrow(df)), "_A_G")
  expect_message(m2 <- prepare_sumstats(write_tmp(df), out_dir = tempfile()),
                 "note: Most SNP IDs are not rsIDs")
  expect_match(m2$notes, "not rsIDs")
})

test_that("missing sample size gives a warning", {
  df <- toy_sumstats()
  df$n <- NULL
  expect_warning(prepare_sumstats(write_tmp(df), out_dir = tempfile(),
                                  verbose = FALSE),
                 "No sample size")
})

test_that("prepare_sumstats validates its inputs", {
  f <- write_tmp(toy_sumstats())
  expect_error(prepare_sumstats(123), "file paths")
  expect_error(prepare_sumstats("no_such_file.txt"), "not found")
  empty <- tempfile("empty_")
  dir.create(empty)
  expect_error(prepare_sumstats(empty), "No summary-statistics")
  expect_error(prepare_sumstats(f, trait.names = c("a", "b")), "1 file")
  expect_error(prepare_sumstats(c(f, f), trait.names = c("a", "a")), "unique")
  expect_error(prepare_sumstats(f, N = c(1, 2)), "one per file")
  expect_error(prepare_sumstats(c(f, f), trait.names = c("a", "b"),
                                population = c("EUR", "EAS", "AFR")),
               "1 or 2 value")
  expect_error(prepare_sumstats(f, col_map = list(zzz = c(SNP = "rsid"))),
               "named by trait")
  expect_error(prepare_sumstats(f, col_map = 1), "must be NULL")
})
