#' Derive trait names from file names
#'
#' Strips the folder and common extensions (`.gz`, `.txt`, `.tsv`, ...,
#' and the `.auto` / `.saige` suffixes of BBJ / TPMI files), and
#' replaces characters that are awkward in file names with `_`.
#'
#' @param files Character vector of paths.
#' @return Character vector of trait names, made unique if needed.
#' @examples
#' trait_names_from_files(c("data/BMI_2018.txt.gz", "data/T2D.tsv"))
#' @export
trait_names_from_files <- function(files) {
  x <- basename(files)
  repeat {
    y <- sub("\\.(gz|bgz|bz2|zip|txt|tsv|csv|tab|assoc|linear|logistic|glm\\.[a-z]+|regenie|ma|sumstats|auto|saige)$",
             "", x, ignore.case = TRUE)
    if (identical(y, x)) break
    x <- y
  }
  x <- gsub("[^A-Za-z0-9_.-]+", "_", x)
  make.unique(x, sep = "_")
}

#' Prepare many summary-statistics files for munging
#'
#' For each input file: detect columns, read, standardise and QC with
#' [read_sumstats()] and [standardize_sumstats()], then write a tab-separated
#' `<trait>_clean.tsv` into `out_dir` with column names that GenomicSEM's
#' munge() reads unambiguously. A `manifest.tsv` summarising every file is
#' written too.
#'
#' @param input Either a character vector of file paths, or the path of one
#'   folder (all files found by [list_sumstats()] are used).
#' @param out_dir Output folder (created if needed).
#' @param trait.names Optional trait names, one per file. Default: derived
#'   from file names with [trait_names_from_files()].
#' @param dict Dictionary from [gsem_dictionary()].
#' @param col_map Optional column mapping: one named vector applied to every
#'   file, or a list of named vectors named by trait.
#' @param N Optional sample sizes, one per file (use `NA` for files that have
#'   an N column), used only when a file has no sample-size column.
#' @param n_case,n_control Optional total cases and controls, one per file
#'   (`NA` where not needed), e.g. from FinnGen / Pan-UKB manifests or the
#'   BBJ paper. They give effective N for binary traits.
#' @param population Optional population suffix (e.g. `"EUR"` for Pan-UKB),
#'   one for all files or one per file (`NA` where not needed).
#' @param format `"auto"`, `"none"`, or a format name for [detect_format()];
#'   one for all files or one per file.
#' @param fuzzy,use_neff,check_neff,n_filter,snps_only Passed on to
#'   [detect_columns()] and [standardize_sumstats()].
#' @param overwrite Overwrite existing clean files?
#' @param verbose Print progress?
#' @return A `data.frame` (the manifest) with one row per trait:
#'   `trait`, `input_file`, `clean_file`, `n_input`, `n_clean`,
#'   `format`, `effect_from`, `n_type`, `median_N`, `sample_prev_hint` (0.5
#'   when effective N was used, else `NA`), `columns` (the detected mapping)
#'   and `notes` (automatic fixes and warnings, separated by ` | `).
#' @examples
#' dir <- system.file("extdata", package = "autoGSEM")
#' man <- prepare_sumstats(dir, out_dir = tempfile("clean_"))
#' man[, c("trait", "n_input", "n_clean", "effect_from", "n_type")]
#' @export
prepare_sumstats <- function(input, out_dir = "autoGSEM_output",
                             trait.names = NULL, dict = gsem_dictionary(),
                             col_map = NULL, N = NULL, n_case = NULL,
                             n_control = NULL, population = NULL,
                             format = "auto", fuzzy = TRUE, use_neff = TRUE,
                             check_neff = TRUE, n_filter = NULL,
                             snps_only = TRUE, overwrite = FALSE,
                             verbose = TRUE) {
  files <- resolve_input(input)
  k <- length(files)
  if (is.null(trait.names)) trait.names <- trait_names_from_files(files)
  if (length(trait.names) != k) {
    stop("`trait.names` has ", length(trait.names), " name(s) for ", k,
         " file(s).", call. = FALSE)
  }
  if (anyDuplicated(trait.names)) {
    stop("`trait.names` must be unique.", call. = FALSE)
  }
  N <- per_file(N, k, "N", recycle = FALSE)
  n_case <- per_file(n_case, k, "n_case", recycle = FALSE)
  n_control <- per_file(n_control, k, "n_control", recycle = FALSE)
  population <- per_file(population, k, "population")
  format <- per_file(format, k, "format")
  col_maps <- expand_col_map(col_map, trait.names)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  or_null <- function(v) if (is.na(v)) NULL else v
  rows <- vector("list", k)
  for (i in seq_len(k)) {
    if (verbose) message("[", i, "/", k, "] ", trait.names[i], " <- ",
                         basename(files[i]))
    rows[[i]] <- process_one(
      files[i], trait.names[i], out_dir, overwrite, verbose,
      read_args = list(dict = dict, col_map = col_maps[[i]], fuzzy = fuzzy,
                       population = or_null(population[i]),
                       format = format[i]),
      std_args = list(N = or_null(N[i]), n_case = or_null(n_case[i]),
                      n_control = or_null(n_control[i]), use_neff = use_neff,
                      check_neff = check_neff, n_filter = n_filter,
                      snps_only = snps_only))
  }
  finish_prepared(rows, out_dir)
}

# Read, standardise and write one file; return its manifest row.
process_one <- function(file, trait, out_dir, overwrite, verbose, read_args,
                        std_args) {
  out_file <- file.path(out_dir, paste0(trait, "_clean.tsv"))
  if (file.exists(out_file) && !overwrite) {
    stop("File exists: ", out_file, ". Use `overwrite = TRUE`.", call. = FALSE)
  }
  raw <- do.call(read_sumstats, c(list(file), read_args))
  notes <- character(0)
  clean <- withCallingHandlers(
    do.call(standardize_sumstats, c(list(raw), std_args)),
    warning = function(w) {
      notes <<- c(notes, conditionMessage(w))
      if (verbose) message("      note: ", conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  data.table::fwrite(clean, out_file, sep = "\t", na = "NA", quote = FALSE)
  cm <- attr(raw, "colmap")
  n_type <- attr(clean, "n_type")
  if (verbose) message("      ", nrow(raw), " -> ", nrow(clean),
                       " variants | effect: ", attr(clean, "effect_from"),
                       " | N: ", n_type)
  data.frame(
    trait = trait,
    input_file = normalizePath(file, winslash = "/"),
    clean_file = normalizePath(out_file, winslash = "/"),
    n_input = nrow(raw),
    n_clean = nrow(clean),
    format = if (is.na(attr(cm, "format"))) "" else attr(cm, "format"),
    effect_from = attr(clean, "effect_from"),
    n_type = n_type,
    median_N = if ("N" %in% names(clean)) {
      stats::median(clean$N, na.rm = TRUE)
    } else NA_real_,
    sample_prev_hint = if (n_type == "Neff") 0.5 else NA_real_,
    columns = paste0(names(cm), "=", unclass(cm), collapse = "; "),
    notes = paste(notes, collapse = " | "),
    stringsAsFactors = FALSE
  )
}

# Bind rows, write manifest.tsv, warn about traits without sample size.
finish_prepared <- function(rows, out_dir) {
  manifest <- do.call(rbind, rows)
  utils::write.table(manifest, file.path(out_dir, "manifest.tsv"), sep = "\t",
                     quote = FALSE, row.names = FALSE)
  no_n <- manifest$trait[manifest$n_type == "none"]
  if (length(no_n)) {
    warning("No sample size for: ", paste(no_n, collapse = ", "),
            ". Supply `N` here or in run_munge().", call. = FALSE)
  }
  manifest
}

# Expand a per-file argument: NULL -> NA, length 1 -> recycled (if allowed).
per_file <- function(x, k, name, recycle = TRUE) {
  if (is.null(x)) return(rep(NA, k))
  if (recycle && length(x) == 1L) return(rep(x, k))
  if (length(x) != k) {
    stop("`", name, "` must have ", if (recycle) "1 or ", k,
         " value(s), one per file (use NA where not needed).", call. = FALSE)
  }
  x
}

# Turn `input` (files or one folder) into a vector of existing files.
resolve_input <- function(input) {
  if (!is.character(input) || !length(input)) {
    stop("`input` must be file paths or one folder path.", call. = FALSE)
  }
  if (length(input) == 1L && dir.exists(input)) {
    files <- list_sumstats(input)
    if (!length(files)) stop("No summary-statistics files found in ", input,
                             call. = FALSE)
    return(files)
  }
  miss <- input[!file.exists(input)]
  if (length(miss)) {
    stop("File(s) not found: ", paste(miss, collapse = ", "), call. = FALSE)
  }
  input
}

# Turn `col_map` into a list with one entry (or NULL) per trait.
expand_col_map <- function(col_map, trait.names) {
  if (is.null(col_map)) return(vector("list", length(trait.names)))
  if (is.character(col_map)) {
    return(rep(list(col_map), length(trait.names)))
  }
  if (is.list(col_map)) {
    bad <- setdiff(names(col_map), trait.names)
    if (is.null(names(col_map)) || length(bad)) {
      stop("A `col_map` list must be named by trait; unknown: ",
           paste(bad, collapse = ", "), call. = FALSE)
    }
    out <- vector("list", length(trait.names))
    names(out) <- trait.names
    out[names(col_map)] <- col_map
    return(unname(out))
  }
  stop("`col_map` must be NULL, a named character vector, or a list.",
       call. = FALSE)
}
