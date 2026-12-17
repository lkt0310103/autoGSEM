#' List summary-statistics files in a folder
#'
#' @param dir Folder to search.
#' @param pattern Regular expression for file names to keep. The default
#'   keeps common text and compressed formats.
#' @param exclude Regular expression for file names to drop. The default
#'   drops munged output (`*.sumstats.gz`), logs, manifests (`*manifest.csv`,
#'   `*manifest.xlsx`, `manifest.tsv`) and the files written by
#'   [prepare_sumstats()], so a folder can be re-run safely.
#' @param recursive Search sub-folders?
#' @return Character vector of full paths, sorted.
#' @examples
#' list_sumstats(system.file("extdata", package = "autoGSEM"))
#' @export
list_sumstats <- function(dir,
                          pattern = "\\.(txt|tsv|csv|tab|assoc|linear|logistic|glm\\.[a-z]+|regenie|ma|meta|auto|gz|bgz|bz2|zst)$",
                          exclude = "(\\.sumstats(\\.gz)?|\\.log|_clean\\.tsv|manifest\\.(tsv|csv|xlsx))$",
                          recursive = FALSE) {
  if (length(dir) != 1L || !dir.exists(dir)) {
    stop("Folder not found: ", dir, call. = FALSE)
  }
  f <- list.files(dir, pattern = pattern, full.names = TRUE,
                  recursive = recursive, ignore.case = TRUE)
  if (!is.null(exclude)) f <- f[!grepl(exclude, basename(f), ignore.case = TRUE)]
  sort(normalizePath(f, winslash = "/"))
}

#' Read one summary-statistics file with automatic column detection
#'
#' Reads only the header first, detects column roles with
#' [detect_columns()], then reads only the detected columns and renames them
#' to the standard names.
#'
#' Handles common file quirks:
#' * leading `##` meta-data lines (PGC VCF-style tsv, PGC-PTSD) and a stray
#'   `character(0)` line before the header are skipped;
#' * `.gz` and `.bgz` (bgzip, e.g. Pan-UKB) are read directly (needs
#'   'R.utils'); `.zst` must be decompressed first;
#' * `#NA` and `.` are read as missing;
#' * PGC daner headers `FRQ_A_<n>` / `FRQ_U_<n>` give the total case and
#'   control counts, kept in attribute `header_counts` and used by
#'   [standardize_sumstats()] when the file has no per-SNP counts.
#'
#' @param file Path to a delimited text file.
#' @param dict,col_map,fuzzy,population,format Passed to [detect_columns()].
#' @param nrows Number of rows to read (default all); handy for a quick look.
#' @param verbose Print the detected mapping?
#' @param ... Further arguments to [data.table::fread()], e.g. `sep`.
#' @return A `data.table` with standard column names and attributes
#'   `colmap` (the detection result) and, when found, `header_counts`.
#' @examples
#' f <- system.file("extdata", "trait2_metal.tsv", package = "autoGSEM")
#' ss <- read_sumstats(f, verbose = TRUE)
#' head(ss)
#' @export
read_sumstats <- function(file, dict = gsem_dictionary(), col_map = NULL,
                          fuzzy = TRUE, population = NULL, format = "auto",
                          nrows = Inf, verbose = FALSE, ...) {
  if (length(file) != 1L || !file.exists(file)) {
    stop("File not found: ", file, call. = FALSE)
  }
  if (grepl("\\.zst$", file, ignore.case = TRUE)) {
    stop("Cannot read .zst files directly; decompress first, e.g. ",
         "`zstd -d ", basename(file), "`.", call. = FALSE)
  }
  compressed <- grepl("\\.(gz|bgz|bz2)$", file, ignore.case = TRUE)
  if (compressed && !requireNamespace("R.utils", quietly = TRUE)) {
    stop("Reading compressed files needs the 'R.utils' package: ",
         "install.packages(\"R.utils\")", call. = FALSE)
  }
  path <- fread_path(file)
  skip <- count_preamble(file)
  header <- names(data.table::fread(path, nrows = 0L, skip = skip, ...))
  colmap <- detect_columns(header, dict = dict, col_map = col_map,
                           fuzzy = fuzzy, population = population,
                           format = format)
  if (verbose) {
    cat("File:", basename(file), "\n")
    print(colmap)
  }
  check_required(colmap, file = file)

  dt <- data.table::fread(path, select = unname(unclass(colmap)),
                          nrows = nrows, skip = skip, showProgress = FALSE,
                          na.strings = c("", "NA", "NaN", ".", "#NA"), ...)
  data.table::setnames(dt, unname(unclass(colmap)), names(colmap))
  data.table::setcolorder(dt, names(colmap))
  data.table::setattr(dt, "colmap", colmap)
  hc <- header_counts(header)
  if (!is.null(hc) && !any(c("N_CASE", "N_CONTROL") %in% names(colmap))) {
    data.table::setattr(dt, "header_counts", hc)
  }
  dt
}

# fread only recognises .gz/.bz2; give bgzip files a .gz alias.
# A symlink is cheap, but on Windows file.info() reports the link's own size
# (0), so fread() treats it as an empty file: copy there, and fall back to a
# copy anywhere the link does not report the original file's size.
fread_path <- function(file) {
  if (!grepl("\\.bgz$", file, ignore.case = TRUE)) return(file)
  alias <- tempfile(fileext = ".gz")
  linked <- .Platform$OS.type != "windows" &&
    isTRUE(suppressWarnings(file.symlink(normalizePath(file), alias))) &&
    isTRUE(file.size(alias) == file.size(file))
  if (!linked) {
    unlink(alias)
    if (!file.copy(file, alias)) {
      stop("Could not create a .gz copy of ", file, " in tempdir().",
           call. = FALSE)
    }
  }
  alias
}

# Number of meta-data lines before the header: lines starting with "##",
# blank lines, and the literal "character(0)" left by some R exports.
count_preamble <- function(file, max_lines = 5000L) {
  con <- if (grepl("\\.bz2$", file, ignore.case = TRUE)) bzfile(file, "r") else
    gzfile(file, "r")
  on.exit(close(con))
  lines <- readLines(con, n = max_lines, warn = FALSE)
  junk <- grepl("^##", lines) | trimws(lines) == "" |
    trimws(lines) == "character(0)"
  first <- which(!junk)[1]
  if (is.na(first)) 0L else first - 1L
}

# Case and control totals from PGC daner headers FRQ_A_<n> / FRQ_U_<n>.
header_counts <- function(header) {
  a <- regmatches(header, regexec("^FRQ_A_([0-9]+)$", header, ignore.case = TRUE))
  u <- regmatches(header, regexec("^FRQ_U_([0-9]+)$", header, ignore.case = TRUE))
  a <- unlist(lapply(a, `[`, 2))
  u <- unlist(lapply(u, `[`, 2))
  a <- a[!is.na(a)]
  u <- u[!is.na(u)]
  if (length(a) != 1L || length(u) != 1L) return(NULL)
  c(N_CASE = as.numeric(a), N_CONTROL = as.numeric(u))
}
