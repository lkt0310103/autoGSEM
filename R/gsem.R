# Fetch a function from GenomicSEM, with a helpful error if it is missing.
# Kept as a separate function so tests can replace it with a mock.
get_gsem_fun <- function(name) {
  if (!requireNamespace("GenomicSEM", quietly = TRUE)) {
    stop("This step needs the 'GenomicSEM' package. Install it with:\n",
         "  remotes::install_github(\"GenomicSEM/GenomicSEM\")", call. = FALSE)
  }
  getExportedValue("GenomicSEM", name)
}

# Run `expr` with the working directory set to `dir` (GenomicSEM writes its
# outputs and logs to the working directory).
with_dir <- function(dir, expr) {
  old <- setwd(dir)
  on.exit(setwd(old), add = TRUE)
  force(expr)
}

#' Munge prepared summary statistics with GenomicSEM
#'
#' Thin wrapper around `GenomicSEM::munge()` that takes the manifest from
#' [prepare_sumstats()] (or file paths), works inside `out_dir`, and returns
#' the paths of the `.sumstats.gz` files.
#'
#' @param x A manifest from [prepare_sumstats()], or a character vector of
#'   cleaned file paths.
#' @param hm3 Path to the HapMap3 SNP list (e.g. `w_hm3.snplist`).
#' @param trait.names Trait names; taken from the manifest when `x` is one.
#' @param N Optional sample sizes, one per trait (`NA` = use the file's N
#'   column).
#' @param info.filter,maf.filter QC thresholds passed to munge.
#' @param out_dir Folder for the munged files and the log.
#' @param log.name Prefix for the munge log file.
#' @param ... Further arguments to `GenomicSEM::munge()`, e.g. `parallel`.
#' @return Character vector of full paths to `<trait>.sumstats.gz`, named by
#'   trait.
#' @examples
#' \dontrun{
#' man <- prepare_sumstats("my_gwas_folder", out_dir = "out")
#' munged <- run_munge(man, hm3 = "w_hm3.snplist", out_dir = "out")
#' }
#' @export
run_munge <- function(x, hm3, trait.names = NULL, N = NULL,
                      info.filter = 0.9, maf.filter = 0.01,
                      out_dir = "autoGSEM_output", log.name = "autoGSEM",
                      ...) {
  if (is.data.frame(x)) {
    if (!all(c("clean_file", "trait") %in% names(x))) {
      stop("`x` must be a manifest from prepare_sumstats().", call. = FALSE)
    }
    files <- x$clean_file
    if (is.null(trait.names)) trait.names <- x$trait
    no_n <- x$n_type == "none"
  } else {
    files <- x
    if (is.null(trait.names)) trait.names <- trait_names_from_files(files)
    no_n <- rep(FALSE, length(files))
  }
  k <- length(files)
  if (length(trait.names) != k) {
    stop("`trait.names` must have one name per file.", call. = FALSE)
  }
  if (is.null(N)) N <- rep(NA_real_, k)
  if (length(N) != k) stop("`N` must have one value per file.", call. = FALSE)
  need_n <- no_n & is.na(N)
  if (any(need_n)) {
    stop("No sample size for: ", paste(trait.names[need_n], collapse = ", "),
         ". Give it in `N`.", call. = FALSE)
  }
  miss <- files[!file.exists(files)]
  if (length(miss)) stop("File(s) not found: ", paste(miss, collapse = ", "),
                         call. = FALSE)
  if (!file.exists(hm3)) stop("HapMap3 SNP list not found: ", hm3, call. = FALSE)

  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  files <- normalizePath(files, winslash = "/")
  hm3 <- normalizePath(hm3, winslash = "/")
  munge <- get_gsem_fun("munge")
  with_dir(out_dir, munge(files = files, hm3 = hm3, trait.names = trait.names,
                          N = N, info.filter = info.filter,
                          maf.filter = maf.filter, log.name = log.name, ...))
  out <- file.path(normalizePath(out_dir, winslash = "/"),
                   paste0(trait.names, ".sumstats.gz"))
  if (!all(file.exists(out))) {
    stop("munge() did not produce: ",
         paste(basename(out[!file.exists(out)]), collapse = ", "),
         ". See the munge log in ", out_dir, call. = FALSE)
  }
  stats::setNames(out, trait.names)
}

#' Run multivariable LD score regression with GenomicSEM
#'
#' Wrapper around `GenomicSEM::ldsc()` (always with `stand = TRUE`, so genetic
#' correlations and their standard errors are available) that returns the
#' raw output together with tidy h2 and rg tables.
#'
#' @param munged Paths to `.sumstats.gz` files, e.g. from [run_munge()].
#' @param ld,wld Folders with LD scores and weights (containing
#'   `1.l2.ldscore.gz` ... `22.l2.ldscore.gz`), e.g. `eur_w_ld_chr/`.
#' @param trait.names Trait names; default from the names of `munged` or the
#'   file names.
#' @param sample.prev,population.prev Sample and population prevalence, one
#'   per trait; `NA` for continuous traits (default). Both must be given for
#'   a trait to get liability-scale h2. When effective N was used for a
#'   binary trait, its sample prevalence is 0.5.
#' @param out_dir Folder for the ldsc log.
#' @param ldsc.log Prefix for the ldsc log file.
#' @param ... Further arguments to `GenomicSEM::ldsc()`.
#' @return An object of class `gsem_ldsc`: a list with `ldsc` (the raw
#'   GenomicSEM output: `S`, `V`, `I`, `N`, `m`, `S_Stand`, `V_Stand`), `h2`
#'   (from [extract_h2()]), `rg` (from [extract_rg()]) and `trait.names`.
#' @examples
#' \dontrun{
#' res <- run_ldsc(munged, ld = "eur_w_ld_chr/", wld = "eur_w_ld_chr/",
#'                 sample.prev = c(NA, 0.5), population.prev = c(NA, 0.1))
#' res$h2
#' res$rg
#' }
#' @export
run_ldsc <- function(munged, ld, wld, trait.names = NULL, sample.prev = NULL,
                     population.prev = NULL, out_dir = "autoGSEM_output",
                     ldsc.log = "autoGSEM", ...) {
  k <- length(munged)
  if (is.null(trait.names)) {
    trait.names <- if (!is.null(names(munged))) names(munged) else
      trait_names_from_files(munged)
  }
  if (length(trait.names) != k) {
    stop("`trait.names` must have one name per file.", call. = FALSE)
  }
  if (is.null(sample.prev)) sample.prev <- rep(NA_real_, k)
  if (is.null(population.prev)) population.prev <- rep(NA_real_, k)
  if (length(sample.prev) != k || length(population.prev) != k) {
    stop("`sample.prev` and `population.prev` need one value per trait ",
         "(NA for continuous traits).", call. = FALSE)
  }
  half <- xor(is.na(sample.prev), is.na(population.prev))
  if (any(half)) {
    warning("Only one of sample.prev / population.prev given for: ",
            paste(trait.names[half], collapse = ", "),
            "; h2 stays on the observed scale for these.", call. = FALSE)
  }
  miss <- munged[!file.exists(munged)]
  if (length(miss)) stop("File(s) not found: ", paste(miss, collapse = ", "),
                         call. = FALSE)
  for (d in unique(c(ld, wld))) {
    if (!dir.exists(d)) stop("LD score folder not found: ", d, call. = FALSE)
    if (!file.exists(file.path(d, "1.l2.ldscore.gz"))) {
      warning("No 1.l2.ldscore.gz in ", d, "; is this the right folder?",
              call. = FALSE)
    }
  }
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  munged <- normalizePath(munged, winslash = "/")
  ld <- normalizePath(ld, winslash = "/")
  wld <- normalizePath(wld, winslash = "/")

  ldsc <- get_gsem_fun("ldsc")
  out <- with_dir(out_dir, ldsc(traits = munged, sample.prev = sample.prev,
                                population.prev = population.prev, ld = ld,
                                wld = wld, trait.names = trait.names,
                                stand = TRUE, ldsc.log = ldsc.log, ...))
  structure(list(ldsc = out,
                 h2 = extract_h2(out, trait.names),
                 rg = if (k > 1L) extract_rg(out, trait.names) else NULL,
                 trait.names = trait.names),
            class = "gsem_ldsc")
}

#' @export
print.gsem_ldsc <- function(x, digits = 3, ...) {
  cat("<gsem_ldsc>", length(x$trait.names), "trait(s)\n\nSNP heritability:\n")
  print(x$h2, digits = digits, row.names = FALSE)
  if (!is.null(x$rg)) {
    cat("\nGenetic correlations:\n")
    print(x$rg, digits = digits, row.names = FALSE)
  }
  invisible(x)
}

# Index matrix mapping S[i, j] to its position in vech(S), the order GenomicSEM
# uses for the rows/columns of V (lower triangle incl. diagonal, by column).
vech_index <- function(k) {
  m <- matrix(0L, k, k)
  m[lower.tri(m, diag = TRUE)] <- seq_len(k * (k + 1L) / 2L)
  m[upper.tri(m)] <- t(m)[upper.tri(m)]
  m
}

as_ldsc_list <- function(x) {
  if (inherits(x, "gsem_ldsc")) x <- x$ldsc
  if (!is.list(x) || is.null(x$S) || is.null(x$V)) {
    stop("`x` must be GenomicSEM ldsc() output (with S and V) or a gsem_ldsc ",
         "object.", call. = FALSE)
  }
  k <- nrow(x$S)
  if (!all(dim(x$V) == k * (k + 1) / 2)) {
    stop("Dimensions of V do not match S.", call. = FALSE)
  }
  x
}

pick_names <- function(S, trait.names) {
  k <- nrow(S)
  if (is.null(trait.names)) trait.names <- colnames(S)
  if (is.null(trait.names)) trait.names <- paste0("trait", seq_len(k))
  if (length(trait.names) != k) {
    stop("`trait.names` must have ", k, " names.", call. = FALSE)
  }
  trait.names
}

#' Extract SNP heritability from ldsc output
#'
#' @param x GenomicSEM `ldsc()` output, or a `gsem_ldsc` object.
#' @param trait.names Optional trait names (default: column names of `S`).
#' @return A `data.frame` with `trait`, `h2`, `h2_se`, `h2_z`, `h2_p` and the
#'   LDSC `intercept` (when available). h2 is on the liability scale for traits
#'   whose prevalences were given to ldsc, otherwise on the observed scale.
#' @examples
#' # A toy ldsc-like result for two traits
#' S <- matrix(c(0.20, 0.05, 0.05, 0.10), 2, dimnames = list(NULL, c("A", "B")))
#' V <- diag(c(0.0004, 0.0001, 0.0001))
#' extract_h2(list(S = S, V = V, I = diag(c(1.01, 0.99))))
#' @export
extract_h2 <- function(x, trait.names = NULL) {
  x <- as_ldsc_list(x)
  S <- x$S
  tn <- pick_names(S, trait.names)
  idx <- diag(vech_index(nrow(S)))
  h2 <- diag(S)
  se <- sqrt(diag(x$V)[idx])
  z <- h2 / se
  out <- data.frame(trait = tn, h2 = h2, h2_se = se, h2_z = z,
                    h2_p = 2 * stats::pnorm(-abs(z)), stringsAsFactors = FALSE)
  if (!is.null(x$I)) out$intercept <- diag(as.matrix(x$I))
  rownames(out) <- NULL
  out
}

#' Extract genetic correlations from ldsc output
#'
#' Uses the standardised matrices (`S_Stand`, `V_Stand`) that ldsc returns
#' with `stand = TRUE`. If they are absent, rg is computed with
#' [stats::cov2cor()] and its standard error is left `NA`.
#'
#' @inheritParams extract_h2
#' @param format `"long"` (one row per trait pair, default) or `"matrix"`
#'   (an rg matrix with the SE matrix in attribute `se`).
#' @return See `format`. The long format has `trait1`, `trait2`, `rg`,
#'   `rg_se`, `rg_z` and `rg_p`.
#' @examples
#' S <- matrix(c(0.20, 0.05, 0.05, 0.10), 2, dimnames = list(NULL, c("A", "B")))
#' V <- diag(c(0.0004, 0.0001, 0.0001))
#' S_Stand <- cov2cor(S)
#' V_Stand <- diag(c(0, 0.01, 0))
#' extract_rg(list(S = S, V = V, S_Stand = S_Stand, V_Stand = V_Stand))
#' @export
extract_rg <- function(x, trait.names = NULL, format = c("long", "matrix")) {
  format <- match.arg(format)
  x <- as_ldsc_list(x)
  S <- x$S
  k <- nrow(S)
  tn <- pick_names(S, trait.names)
  idx <- vech_index(k)
  if (!is.null(x$S_Stand) && !is.null(x$V_Stand)) {
    rg <- x$S_Stand
    se <- matrix(sqrt(diag(x$V_Stand))[idx], k, k)
  } else {
    warning("No S_Stand/V_Stand in ldsc output (run ldsc with stand = TRUE); ",
            "rg SEs are NA.", call. = FALSE)
    rg <- suppressWarnings(stats::cov2cor(S))
    se <- matrix(NA_real_, k, k)
  }
  dimnames(rg) <- dimnames(se) <- list(tn, tn)
  if (format == "matrix") {
    attr(rg, "se") <- se
    return(rg)
  }
  if (k < 2L) stop("Genetic correlations need at least two traits.",
                   call. = FALSE)
  pairs <- which(upper.tri(rg), arr.ind = TRUE)
  pairs <- pairs[order(pairs[, 1], pairs[, 2]), , drop = FALSE]
  r <- rg[pairs]
  s <- se[pairs]
  z <- r / s
  out <- data.frame(trait1 = tn[pairs[, 1]], trait2 = tn[pairs[, 2]],
                    rg = r, rg_se = s, rg_z = z,
                    rg_p = 2 * stats::pnorm(-abs(z)), stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}
