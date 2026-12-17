# Manifest columns. `col_<role>` hold column names as they appear in the file.
.manifest_value_cols <- c("include", "trait", "file", "source", "status",
                          "trait_type", "N", "n_case", "n_control", "pop_prev",
                          "sample_prev", "population", "n_filter", "rsid_ref")
.manifest_role_cols <- paste0("col_", tolower(.standard_cols))
.manifest_numeric <- c("N", "n_case", "n_control", "pop_prev", "sample_prev",
                       "n_filter")
.manifest_cols <- c(.manifest_value_cols, .manifest_role_cols, "notes")

empty_dict <- function() {
  data.frame(standard = character(0), alias = character(0),
             priority = integer(0), stringsAsFactors = FALSE)
}

#' Create a manifest (to review and fill in) for a set of summary statistics
#'
#' Scans each file's header, identifies its source with [match_source()],
#' detects every column with [detect_columns()], and writes one row per file
#' to an Excel (`.xlsx`) or CSV file. Open it, check the rows whose `status`
#' starts with `CHECK`, fill in what is missing (sample sizes, trait type,
#' population prevalence), and run [prepare_from_manifest()] or
#' [gsem_pipeline()] with `manifest =`.
#'
#' @section Manifest columns:
#' \describe{
#'   \item{include}{`TRUE`/`FALSE`: process this row?}
#'   \item{trait}{Trait name used for output files and results.}
#'   \item{file}{Path to the summary-statistics file.}
#'   \item{source}{Source profile from [gsem_sources()]; empty if none matched.}
#'   \item{status}{`OK`, or `CHECK:` followed by what needs attention.}
#'   \item{trait_type}{`binary` or `continuous`.}
#'   \item{N, n_case, n_control}{Sample sizes to use when the file has none
#'     (or only total N for a binary trait). Pre-filled from PGC daner
#'     `FRQ_A_<n>` / `FRQ_U_<n>` headers.}
#'   \item{pop_prev, sample_prev}{Population and sample prevalence for
#'     liability-scale h2 of binary traits. `sample_prev` can stay empty
#'     when effective N is used (0.5 is then applied).}
#'   \item{population}{Ancestry suffix for per-ancestry columns (Pan-UKB).}
#'   \item{n_filter}{Per-SNP N filter (see [standardize_sumstats()]).}
#'   \item{rsid_ref}{Path to a position-to-rsID reference (see
#'     [read_rsid_ref()]) in the file's genome build, for files whose IDs are
#'     not rsIDs (TPMI, Pan-UKB, T2DGGI).}
#'   \item{col_snp ... col_info}{Column name in the file for each role. If
#'     any of these is filled, *only* the filled columns are used for that
#'     row; if all are empty, columns are detected again at run time.}
#'   \item{notes}{Source notes and automatic decisions (read only).}
#' }
#'
#' @param input File paths, or one folder (see [list_sumstats()]).
#' @param file Where to write the manifest: `.xlsx` (needs 'writexl') or
#'   `.csv`. `NULL` returns the table without writing it.
#' @param trait.names Optional trait names; default from file names.
#' @param population Optional ancestry suffix applied to every file.
#' @param dict,fuzzy Passed to [detect_columns()].
#' @param sample_rows Rows read per file to check variant IDs.
#' @param overwrite Overwrite an existing manifest file?
#' @param verbose Print a summary?
#' @return The manifest `data.frame`, invisibly when written to a file.
#' @seealso [read_manifest()], [prepare_from_manifest()], [gsem_sources()]
#' @examples
#' dir <- system.file("extdata", package = "autoGSEM")
#' man <- make_manifest(dir, verbose = FALSE)
#' man[, c("trait", "source", "status", "col_a1", "col_a2")]
#'
#' f <- tempfile(fileext = ".csv")
#' make_manifest(dir, file = f, verbose = FALSE)
#' @export
make_manifest <- function(input, file = NULL, trait.names = NULL,
                          population = NULL, dict = gsem_dictionary(),
                          fuzzy = TRUE, sample_rows = 200L, overwrite = FALSE,
                          verbose = TRUE) {
  files <- resolve_input(input)
  if (is.null(trait.names)) trait.names <- trait_names_from_files(files)
  if (length(trait.names) != length(files)) {
    stop("`trait.names` must have one name per file.", call. = FALSE)
  }
  if (!is.null(file) && file.exists(file) && !overwrite) {
    stop("File exists: ", file, ". Use `overwrite = TRUE`.", call. = FALSE)
  }
  rows <- lapply(seq_along(files), function(i) {
    manifest_row(files[i], trait.names[i], population, dict, fuzzy,
                 sample_rows)
  })
  man <- do.call(rbind, rows)
  rownames(man) <- NULL
  if (verbose) {
    n_check <- sum(man$status != "OK")
    message(nrow(man), " file(s): ", nrow(man) - n_check, " OK, ", n_check,
            " to check.")
    if (n_check) {
      chk <- man[man$status != "OK", c("trait", "status")]
      for (j in seq_len(nrow(chk))) {
        message("  ", chk$trait[j], ": ", sub("^CHECK: ", "", chk$status[j]))
      }
    }
  }
  if (is.null(file)) return(man)
  write_manifest(man, file)
  if (verbose) message("Manifest written to ", file)
  invisible(man)
}

# Build the manifest row for one file.
manifest_row <- function(file, trait, population, dict, fuzzy, sample_rows) {
  row <- as.list(stats::setNames(rep(NA, length(.manifest_cols)),
                                 .manifest_cols))
  row$include <- TRUE
  row$trait <- trait
  row$file <- normalizePath(file, winslash = "/")
  check <- character(0)
  notes <- character(0)

  path <- fread_path(file)
  skip <- count_preamble(file)
  header <- tryCatch(
    suppressWarnings(names(data.table::fread(path, nrows = 0L, skip = skip))),
    error = function(e) NULL)
  if (!length(header)) {
    row$status <- "CHECK: file could not be read"
    return(as.data.frame(row, stringsAsFactors = FALSE))
  }

  src <- match_source(header, population)
  prof <- if (is.na(src)) NULL else .sources[[src]]
  pop <- if (!is.null(population)) population else prof$population
  fmt <- if (!is.null(prof$format)) prof$format else "auto"
  warns <- character(0)
  cm <- withCallingHandlers(
    detect_columns(header, dict = dict,
                   col_map = if (!is.null(prof)) non_empty(source_col_map(src, header, pop)),
                   fuzzy = fuzzy, population = pop, format = fmt),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  method <- attr(cm, "method")
  method[method == "user"] <- paste0("source:", src)
  roles <- names(cm)

  row$source <- if (is.na(src)) NA else as.vector(src)
  row$population <- if (is.null(pop)) NA else pop
  row$n_filter <- if (is.null(prof$n_filter)) NA else prof$n_filter
  for (r in roles) row[[paste0("col_", tolower(r))]] <- cm[[r]]

  # checks
  if (is.na(src)) check <- c(check, "source not recognised, check columns")
  missing <- check_required(cm, error = FALSE)
  if (length(missing)) check <- c(check, paste("missing", paste(missing, collapse = ", ")))
  kw <- roles[method == "keyword"]
  if (length(kw)) {
    check <- c(check, paste0("keyword match ",
                             paste0(kw, "=", cm[kw], collapse = ", ")))
  }
  check <- c(check, warns)

  hc <- header_counts(header)
  has_cc <- all(c("N_CASE", "N_CONTROL") %in% roles)
  if (!is.null(hc) && !has_cc) {
    row$n_case <- hc[["N_CASE"]]
    row$n_control <- hc[["N_CONTROL"]]
    notes <- c(notes, "n_case/n_control taken from FRQ_A_/FRQ_U_ header")
  }
  has_neff <- any(c("N_EFF", "N_EFF_HALF") %in% roles)
  has_n_info <- "N" %in% roles || has_neff || has_cc || !is.null(hc)

  trait_type <- if (!is.null(prof$trait_type)) prof$trait_type else NA
  if (identical(trait_type, "by_counts")) {
    trait_type <- if (has_cc) "binary" else "continuous"
  }
  if (is.na(trait_type)) {
    if (any(c("OR", "N_CASE", "N_EFF", "N_EFF_HALF") %in% roles) ||
        !is.null(hc)) {
      trait_type <- "binary"
    } else {
      trait_type <- "continuous"
      notes <- c(notes, "trait_type guessed as continuous (no OR, case/control or Neff columns): change if binary.")
    }
  }
  row$trait_type <- trait_type

  if (!has_n_info) {
    check <- c(check, if (identical(trait_type, "binary")) {
      "no sample size: fill n_case + n_control"
    } else {
      "no sample size: fill N (or n_case + n_control)"
    })
  } else if (identical(trait_type, "binary") && "N" %in% roles &&
             !has_neff && !has_cc && is.null(hc)) {
    check <- c(check, "binary trait with total N only: fill n_case + n_control")
  }

  if ("SNP" %in% roles && length(missing) == 0L) {
    ids <- tryCatch(
      data.table::fread(path, skip = skip, nrows = sample_rows,
                        select = cm[["SNP"]], showProgress = FALSE,
                        na.strings = c("", "NA", ".", "#NA"))[[1]],
      error = function(e) character(0))
    ids <- sub("[,;].*$", "", as.character(ids[!is.na(ids)]))
    if (length(ids) && mean(grepl("^rs[0-9]+$", ids)) < 0.5) {
      check <- c(check, paste0("IDs are not rsIDs (e.g. ", ids[1],
                               "): fill rsid_ref"))
    }
  } else if (!"SNP" %in% roles && length(missing) == 0L) {
    check <- c(check, "no SNP column: fill rsid_ref")
  }

  fmt_found <- attr(cm, "format")
  if (!is.na(fmt_found)) notes <- c(notes, .format_rules[[fmt_found]]$note)
  if (!is.null(prof$notes)) notes <- c(prof$notes, notes)

  row$status <- if (length(check)) paste("CHECK:", paste(check, collapse = "; ")) else "OK"
  row$notes <- if (length(notes)) paste(notes, collapse = " ") else NA
  as.data.frame(row, stringsAsFactors = FALSE)
}

write_manifest <- function(man, file) {
  if (grepl("\\.xlsx$", file, ignore.case = TRUE)) {
    if (!requireNamespace("writexl", quietly = TRUE)) {
      stop("Writing .xlsx needs the 'writexl' package ",
           "(install.packages(\"writexl\")), or use a .csv file.", call. = FALSE)
    }
    writexl::write_xlsx(man, file)
  } else {
    utils::write.csv(man, file, row.names = FALSE, na = "")
  }
  invisible(file)
}

#' Read and validate a manifest
#'
#' @param manifest Path to an `.xlsx` or `.csv` manifest (as written by
#'   [make_manifest()]), or a `data.frame`. Only the `file` column is
#'   required; missing columns are added empty.
#' @param include_only Drop rows with `include = FALSE`?
#' @return A validated `data.frame` with all manifest columns.
#' @examples
#' f <- tempfile(fileext = ".csv")
#' make_manifest(system.file("extdata", package = "autoGSEM"), file = f,
#'               verbose = FALSE)
#' man <- read_manifest(f)
#' man[, c("trait", "source", "trait_type")]
#' @export
read_manifest <- function(manifest, include_only = TRUE) {
  if (is.character(manifest) && length(manifest) == 1L) {
    if (!file.exists(manifest)) {
      stop("Manifest not found: ", manifest, call. = FALSE)
    }
    if (grepl("\\.xlsx?$", manifest, ignore.case = TRUE)) {
      if (!requireNamespace("readxl", quietly = TRUE)) {
        stop("Reading Excel needs the 'readxl' package ",
             "(install.packages(\"readxl\")).", call. = FALSE)
      }
      m <- as.data.frame(readxl::read_excel(manifest, col_types = "text"),
                         stringsAsFactors = FALSE)
    } else {
      m <- utils::read.csv(manifest, colClasses = "character",
                           na.strings = c("", "NA"), check.names = FALSE)
    }
  } else if (is.data.frame(manifest)) {
    m <- as.data.frame(manifest, stringsAsFactors = FALSE)
  } else {
    stop("`manifest` must be a file path or a data.frame.", call. = FALSE)
  }
  names(m) <- trimws(names(m))
  if (!"file" %in% names(m)) {
    stop("The manifest needs a `file` column.", call. = FALSE)
  }
  for (col in setdiff(.manifest_cols, names(m))) m[[col]] <- NA
  chr <- setdiff(.manifest_cols, c(.manifest_numeric, "include"))
  for (col in chr) {
    v <- trimws(as.character(m[[col]]))
    v[v %in% c("", "NA")] <- NA
    m[[col]] <- v
  }
  m <- m[!is.na(m$file), , drop = FALSE]

  inc <- toupper(trimws(as.character(m$include)))
  inc[is.na(inc) | inc == ""] <- "TRUE"
  bad <- !inc %in% c("TRUE", "FALSE", "T", "F", "1", "0", "YES", "NO", "Y", "N")
  if (any(bad)) {
    stop("`include` must be TRUE/FALSE; found: ",
         paste(unique(m$include[bad]), collapse = ", "), call. = FALSE)
  }
  m$include <- inc %in% c("TRUE", "T", "1", "YES", "Y")

  for (col in .manifest_numeric) {
    v <- trimws(gsub(",", "", as.character(m[[col]])))
    v[v %in% c("", "NA")] <- NA
    num <- suppressWarnings(as.numeric(v))
    bad <- !is.na(v) & is.na(num)
    if (any(bad)) {
      stop("Column `", col, "` must be numeric; found: ",
           paste(unique(v[bad]), collapse = ", "), call. = FALSE)
    }
    m[[col]] <- num
  }

  m$trait_type <- tolower(m$trait_type)
  bad_tt <- !is.na(m$trait_type) & !m$trait_type %in% c("binary", "continuous")
  if (any(bad_tt)) {
    stop("`trait_type` must be binary or continuous; found: ",
         paste(unique(m$trait_type[bad_tt]), collapse = ", "), call. = FALSE)
  }
  bad_src <- !is.na(m$source) & !m$source %in% names(.sources)
  if (any(bad_src)) {
    stop("Unknown source(s): ", paste(unique(m$source[bad_src]), collapse = ", "),
         ". See gsem_sources().", call. = FALSE)
  }
  half <- xor(is.na(m$n_case), is.na(m$n_control))
  if (any(half)) {
    stop("Give both n_case and n_control (row(s) ",
         paste(which(half), collapse = ", "), ").", call. = FALSE)
  }
  if (include_only) m <- m[m$include, , drop = FALSE]
  m$trait[is.na(m$trait)] <- trait_names_from_files(m$file[is.na(m$trait)])
  if (anyDuplicated(m$trait)) {
    stop("Duplicated trait name(s): ",
         paste(unique(m$trait[duplicated(m$trait)]), collapse = ", "),
         call. = FALSE)
  }
  rownames(m) <- NULL
  m[, c(.manifest_cols, setdiff(names(m), .manifest_cols))]
}

#' Prepare summary statistics as described by a manifest
#'
#' For each included row of the manifest: if any `col_*` column is filled,
#' exactly those columns are used; otherwise columns are detected from the
#' row's `source` profile (or [match_source()]) and the dictionary. Sample
#' sizes, `population` and `n_filter` come from the row. Output is the same
#' as [prepare_sumstats()], plus `trait_type`, `sample_prev` and `pop_prev`.
#'
#' @param manifest Manifest path or `data.frame` (see [make_manifest()]).
#' @param out_dir Output folder.
#' @param dict Dictionary used for rows without `col_*` columns.
#' @param use_neff,check_neff,snps_only Passed to [standardize_sumstats()].
#' @param overwrite Overwrite existing clean files?
#' @param verbose Print progress?
#' @return The prepared manifest `data.frame`; `sample_prev` is the row's
#'   value, or 0.5 when effective N was used for a binary trait.
#' @examples
#' dir <- system.file("extdata", package = "autoGSEM")
#' man <- make_manifest(dir, verbose = FALSE)
#' man$n_case[man$trait == "trait5_saige"] <- 5000
#' man$n_control[man$trait == "trait5_saige"] <- 95000
#' prep <- prepare_from_manifest(man, out_dir = tempfile(), verbose = FALSE)
#' prep[, c("trait", "n_clean", "n_type", "median_N", "sample_prev")]
#' @export
prepare_from_manifest <- function(manifest, out_dir = "autoGSEM_output",
                                  dict = gsem_dictionary(), use_neff = TRUE,
                                  check_neff = TRUE, snps_only = TRUE,
                                  overwrite = FALSE, verbose = TRUE) {
  m <- read_manifest(manifest)
  if (!nrow(m)) stop("No rows to process in the manifest.", call. = FALSE)
  miss <- m$file[!file.exists(m$file)]
  if (length(miss)) {
    stop("File(s) not found: ", paste(miss, collapse = ", "), call. = FALSE)
  }
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  or_null <- function(v) if (is.na(v)) NULL else v
  refs <- list()
  miss_ref <- setdiff(unique(stats::na.omit(m$rsid_ref)), "")
  miss_ref <- miss_ref[!file.exists(miss_ref)]
  if (length(miss_ref)) {
    stop("rsid_ref file(s) not found: ", paste(miss_ref, collapse = ", "),
         call. = FALSE)
  }
  k <- nrow(m)
  rows <- vector("list", k)
  for (i in seq_len(k)) {
    r <- m[i, ]
    if (verbose) message("[", i, "/", k, "] ", r$trait, " <- ",
                         basename(r$file))
    filled <- unlist(r[.manifest_role_cols])
    filled <- filled[!is.na(filled)]
    if (length(filled)) {
      col_map <- stats::setNames(filled, toupper(sub("^col_", "",
                                                     names(filled))))
      read_args <- list(dict = empty_dict(), col_map = col_map, fuzzy = FALSE,
                        format = "none")
    } else {
      read_args <- source_read_args(r$file, r$source, or_null(r$population),
                                    dict)
    }
    ref <- NULL
    if (!is.na(r$rsid_ref)) {
      if (is.null(refs[[r$rsid_ref]])) {
        if (verbose) message("      reading rsID reference ", basename(r$rsid_ref))
        refs[[r$rsid_ref]] <- read_rsid_ref(r$rsid_ref)
      }
      ref <- refs[[r$rsid_ref]]
    }
    rows[[i]] <- process_one(
      r$file, r$trait, out_dir, overwrite, verbose, read_args = read_args,
      std_args = list(N = or_null(r$N), n_case = or_null(r$n_case),
                      n_control = or_null(r$n_control), use_neff = use_neff,
                      check_neff = check_neff, n_filter = or_null(r$n_filter),
                      rsid_ref = ref, snps_only = snps_only))
  }
  out <- finish_prepared(rows, out_dir)
  out$trait_type <- m$trait_type
  out$pop_prev <- m$pop_prev
  out$sample_prev <- ifelse(is.na(m$sample_prev) & out$n_type == "Neff" &
                              m$trait_type %in% "binary",
                            0.5, m$sample_prev)
  utils::write.table(out, file.path(out_dir, "manifest.tsv"), sep = "\t",
                     quote = FALSE, row.names = FALSE)
  out
}

# read_sumstats() arguments for a row without explicit columns.
source_read_args <- function(file, source, population, dict) {
  header <- names(data.table::fread(fread_path(file), nrows = 0L,
                                    skip = count_preamble(file)))
  if (is.na(source)) source <- match_source(header, population)
  if (is.na(source)) {
    return(list(dict = dict, population = population))
  }
  prof <- .sources[[source]]
  pop <- if (!is.null(population)) population else prof$population
  list(dict = dict, col_map = non_empty(source_col_map(source, header, pop)),
       population = pop,
       format = if (is.null(prof$format)) "auto" else prof$format)
}

non_empty <- function(x) if (length(x)) x else NULL
