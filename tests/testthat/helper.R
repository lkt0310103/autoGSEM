ext <- function(...) system.file("extdata", ..., package = "autoGSEM")

# Write a small sumstats table to a temp file and return its path.
write_tmp <- function(df, ext = ".tsv", sep = "\t") {
  f <- tempfile(fileext = ext)
  utils::write.table(df, f, sep = sep, quote = FALSE, row.names = FALSE)
  f
}

toy_sumstats <- function(n = 5) {
  data.frame(
    rsid = paste0("rs", seq_len(n)),
    effect_allele = rep(c("A", "C"), length.out = n),
    other_allele = rep(c("G", "T"), length.out = n),
    beta = seq(-0.02, 0.02, length.out = n),
    se = rep(0.01, n),
    p = rep(0.05, n),
    n = rep(1000, n),
    stringsAsFactors = FALSE
  )
}

# Mimic GenomicSEM::ldsc() output for k traits (stand = TRUE).
fake_ldsc_output <- function(k = 3, stand = TRUE) {
  set.seed(1)
  h2 <- seq(0.1, 0.3, length.out = k)
  R <- matrix(0.3, k, k)
  diag(R) <- 1
  D <- diag(sqrt(h2), nrow = k)
  S <- D %*% R %*% D
  colnames(S) <- paste0("T", seq_len(k))
  nv <- k * (k + 1) / 2
  V <- diag(seq(1e-4, 1e-3, length.out = nv), nrow = nv)
  out <- list(V = V, S = S, I = diag(rep(1.02, k), nrow = k), N = rep(1e4, nv),
              m = 1173569)
  if (stand) {
    out$S_Stand <- stats::cov2cor(S)
    out$V_Stand <- diag(seq(1e-3, 1e-2, length.out = nv), nrow = nv)
  }
  out
}

# ---- GenomicSEM mocks ---------------------------------------------------

fake_munge <- function(files, hm3, trait.names, N, info.filter, maf.filter,
                       log.name, ...) {
  for (t in trait.names) {
    con <- gzfile(paste0(t, ".sumstats.gz"), "w")
    writeLines("SNP\tN\tZ\tA1\tA2", con)
    close(con)
  }
  writeLines("log", paste0(log.name, "_munge.log"))
  invisible(NULL)
}

fake_ldsc <- function(traits, sample.prev, population.prev, ld, wld,
                      trait.names, stand, ldsc.log, ...) {
  stopifnot(isTRUE(stand))
  out <- fake_ldsc_output(length(traits))
  colnames(out$S) <- trait.names
  out
}

mock_gsem <- function(name) switch(name, munge = fake_munge, ldsc = fake_ldsc)

make_ld_dir <- function() {
  d <- tempfile("ld_")
  dir.create(d)
  file.create(file.path(d, "1.l2.ldscore.gz"))
  d
}

