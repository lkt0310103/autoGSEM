#' Standardise and quality-control a summary-statistics table
#'
#' Takes a table with standard column names (from [read_sumstats()]) and
#' returns a munge-ready table:
#'
#' * **Variant ID** -- multi-ID cells (`rs1,rs2`, FinnGen/KoGES `rsids`) keep
#'   the first ID; rows without an ID are dropped; duplicated IDs keep their
#'   first occurrence. If there is no SNP column but CHR and BP exist, an ID
#'   `CHR:BP` is built. Both cases warn when most IDs are not rsIDs, because
#'   munge matches HapMap3 by rsID, unless `rsid_ref` is given: then IDs are
#'   replaced by the rsID found at the same chromosome and position (and
#'   allele pair, when the reference has alleles), and variants not found are
#'   dropped.
#' * **Chromosome** -- a leading `chr` is removed (GSCAN).
#' * **P value** -- `LOG10P` is converted to `P`; `P = 0` is replaced by the
#'   smallest positive double; rows with missing or out-of-range P are dropped.
#' * **Effect** -- per row, `BETA` if present, else `log(OR)`, else `Z`
#'   (munge only uses the sign of the effect and recomputes Z from P, which
#'   also makes SAIGE's Firth-corrected BETA/SE harmless).
#' * **Alleles** -- upper-cased; with `snps_only = TRUE`, only single-base
#'   A/C/G/T alleles with `A1 != A2` are kept.
#' * **Allele frequency** -- converted to minor allele frequency `MAF`.
#' * **Sample size** -- see below.
#'
#' @section Sample size:
#' Case and control counts come, in order of preference, from `n_case` /
#' `n_control`, from per-SNP columns, or from PGC daner headers
#' (`FRQ_A_<n>` / `FRQ_U_<n>`). With counts available, the expected effective
#' N is \eqn{N_{eff} = 4 / (1/N_{case} + 1/N_{control})}.
#'
#' Column names for effective N are not reliable across PGC releases (PGC3
#' SCZ `NEFF` and Lam 2019 `Neff` hold *half* of Neff). With
#' `check_neff = TRUE` and counts available, the median of the effective-N
#' column is compared with the median expected Neff:
#' * an `N_EFF` column at 0.4--0.6 times the expectation is doubled;
#' * an `N_EFF_HALF` column whose double exceeds 1.6 times the expectation is
#'   taken as full Neff (not doubled).
#'
#' With `use_neff = TRUE`, effective N is written to `N` (then use
#' `sample.prev = 0.5` in [run_ldsc()]). With `n_filter = f`, variants with
#' `N < f * quantile(N, 0.9)` are dropped (e.g. `f = 1/1.5` for meta-analyses
#' where some variants come from few cohorts).
#'
#' @param x A `data.frame`/`data.table` with standard column names.
#' @param N Optional single number used as sample size when the file has no
#'   sample-size column.
#' @param n_case,n_control Optional single numbers: total cases and controls,
#'   e.g. from the study's documentation (FinnGen, Pan-UKB, BBJ binary
#'   traits). They override per-SNP count columns.
#' @param use_neff Use effective sample size for binary traits when it is
#'   available or can be computed?
#' @param check_neff Check effective-N columns against case/control counts
#'   and fix half-Neff columns?
#' @param n_filter Optional fraction for dropping variants with low per-SNP N.
#' @param rsid_ref Optional position-to-rsID reference (path or table, see
#'   [read_rsid_ref()]) in the same genome build as `x`.
#' @param snps_only Keep only biallelic single-nucleotide variants?
#' @param verbose Print the QC log?
#' @return A `data.table` with columns among `SNP, CHR, BP, A1, A2, BETA, SE,
#'   P, N, MAF, INFO`, and attributes `qc_log` (rows removed per step),
#'   `effect_from` (`"BETA"`, `"OR"` or `"Z"`), `n_type` (`"N"`, `"Neff"`,
#'   `"user"` or `"none"`), `notes` (messages about automatic fixes) and,
#'   when known, `colmap` and `format`.
#' @examples
#' f <- system.file("extdata", "trait4_pgc.txt", package = "autoGSEM")
#' ss <- standardize_sumstats(read_sumstats(f), verbose = TRUE)
#' attr(ss, "effect_from")
#'
#' # BBJ-style SAIGE file: total N in the file, cases/controls from the paper
#' f5 <- system.file("extdata", "trait5_saige.txt", package = "autoGSEM")
#' ss5 <- standardize_sumstats(read_sumstats(f5), n_case = 5000,
#'                             n_control = 95000)
#' unique(ss5$N)
#' @export
standardize_sumstats <- function(x, N = NULL, n_case = NULL, n_control = NULL,
                                 use_neff = TRUE, check_neff = TRUE,
                                 n_filter = NULL, rsid_ref = NULL,
                                 snps_only = TRUE, verbose = FALSE) {
  if (!is.data.frame(x)) stop("`x` must be a data.frame.", call. = FALSE)
  check_count <- function(v, name) {
    if (!is.null(v) && (length(v) != 1L || !is.numeric(v) || is.na(v) ||
                        v <= 0)) {
      stop("`", name, "` must be a single positive number.", call. = FALSE)
    }
  }
  check_count(N, "N")
  check_count(n_case, "n_case")
  check_count(n_control, "n_control")
  if (xor(is.null(n_case), is.null(n_control))) {
    stop("Give both `n_case` and `n_control`, or neither.", call. = FALSE)
  }
  if (!is.null(n_filter) && (length(n_filter) != 1L || !is.numeric(n_filter) ||
                             n_filter <= 0 || n_filter > 1)) {
    stop("`n_filter` must be a single number in (0, 1].", call. = FALSE)
  }

  dt <- data.table::copy(data.table::as.data.table(x))
  has <- function(col) col %in% names(dt)
  notes <- character(0)
  note <- function(...) {
    msg <- paste0(...)
    notes <<- c(notes, msg)
    warning(msg, call. = FALSE)
  }
  log <- data.frame(step = "input", removed = 0L, remaining = nrow(dt),
                    stringsAsFactors = FALSE)
  keep_rows <- function(ok, step) {
    ok[is.na(ok)] <- FALSE
    removed <- sum(!ok)
    if (removed > 0L) dt <<- dt[ok]
    log <<- rbind(log, data.frame(step = step, removed = removed,
                                  remaining = nrow(dt),
                                  stringsAsFactors = FALSE))
  }
  set <- function(col, value) data.table::set(dt, j = col, value = value)
  drop <- function(cols) {
    cols <- intersect(cols, names(dt))
    if (length(cols)) data.table::set(dt, j = cols, value = NULL)
  }

  # types
  for (col in intersect(c("SNP", "CHR", "A1", "A2"), names(dt))) {
    set(col, trimws(as.character(dt[[col]])))
  }
  num_cols <- c("BP", "BETA", "OR", "Z", "SE", "P", "LOG10P", "N", "N_EFF",
                "N_EFF_HALF", "N_CASE", "N_CONTROL", "FRQ", "INFO")
  for (col in intersect(num_cols, names(dt))) {
    set(col, suppressWarnings(as.numeric(dt[[col]])))
  }
  if (has("CHR")) set("CHR", sub("^chr", "", dt[["CHR"]], ignore.case = TRUE))

  # variant ID
  if (!has("SNP")) {
    if (!all(c("CHR", "BP") %in% names(dt))) {
      stop("No SNP column and no CHR + BP to build one.", call. = FALSE)
    }
    if (is.null(rsid_ref)) {
      note("No SNP (rsID) column: building IDs as CHR:BP. GenomicSEM munge ",
           "matches HapMap3 by rsID, so these will not match unless your ",
           "reference uses the same IDs.")
    }
    set("SNP", paste0(dt[["CHR"]], ":",
                      format(dt[["BP"]], scientific = FALSE, trim = TRUE)))
  } else {
    set("SNP", sub("[,;].*$", "", dt[["SNP"]]))
    ids <- dt[["SNP"]][!is.na(dt[["SNP"]]) & dt[["SNP"]] != ""]
    if (is.null(rsid_ref) && length(ids) &&
        mean(grepl("^rs[0-9]+$", ids)) < 0.5) {
      note("Most SNP IDs are not rsIDs (e.g. ", ids[1], "). GenomicSEM ",
           "munge matches HapMap3 by rsID; map IDs to rsIDs first.")
    }
  }
  keep_rows(!is.na(dt[["SNP"]]) & dt[["SNP"]] != "", "missing SNP ID")

  # P value
  if (!has("P")) {
    if (!has("LOG10P")) stop("No P or LOG10P column.", call. = FALSE)
    set("P", 10^(-dt[["LOG10P"]]))
  }
  drop("LOG10P")
  keep_rows(!is.na(dt[["P"]]) & dt[["P"]] >= 0 & dt[["P"]] <= 1,
            "missing or out-of-range P")
  zero_p <- dt[["P"]] == 0
  if (any(zero_p)) {
    set("P", ifelse(zero_p, .Machine$double.xmin, dt[["P"]]))
    if (verbose) message(sum(zero_p), " P value(s) of 0 set to ",
                         signif(.Machine$double.xmin, 3))
  }

  # effect: BETA, else log(OR), else Z, row by row
  sources <- intersect(c("BETA", "OR", "Z"), names(dt))
  if (!length(sources)) stop("No effect column (BETA, OR or Z).", call. = FALSE)
  effect_from <- sources[1]
  beta <- rep(NA_real_, nrow(dt))
  if (has("BETA")) beta <- dt[["BETA"]]
  if (has("OR")) {
    or <- dt[["OR"]]
    lor <- rep(NA_real_, length(or))
    ok <- !is.na(or) & or > 0
    lor[ok] <- log(or[ok])
    beta <- ifelse(is.na(beta), lor, beta)
  }
  if (has("Z")) beta <- ifelse(is.na(beta), dt[["Z"]], beta)
  set("BETA", beta)
  drop(c("OR", "Z"))
  keep_rows(is.finite(dt[["BETA"]]), "missing effect")

  # alleles
  set("A1", toupper(dt[["A1"]]))
  set("A2", toupper(dt[["A2"]]))
  if (snps_only) {
    base <- c("A", "C", "G", "T")
    keep_rows(dt[["A1"]] %in% base & dt[["A2"]] %in% base &
                dt[["A1"]] != dt[["A2"]], "non-SNP or invalid alleles")
  }

  # position -> rsID
  if (!is.null(rsid_ref)) {
    if (!all(c("CHR", "BP") %in% names(dt))) {
      stop("`rsid_ref` needs CHR and BP columns in the summary statistics.",
           call. = FALSE)
    }
    set("SNP", lookup_rsid(dt, read_rsid_ref(rsid_ref)))
    keep_rows(!is.na(dt[["SNP"]]), "no rsID in reference")
  }

  # duplicates
  keep_rows(!duplicated(dt[["SNP"]]), "duplicated SNP ID")

  # allele frequency -> MAF
  if (has("FRQ")) {
    f <- dt[["FRQ"]]
    f[f < 0 | f > 1] <- NA
    set("MAF", pmin(f, 1 - f))
    drop("FRQ")
  }

  # sample size
  if (!is.null(n_case)) {
    set("N_CASE", rep(n_case, nrow(dt)))
    set("N_CONTROL", rep(n_control, nrow(dt)))
  }
  hc <- attr(x, "header_counts")
  if (!is.null(hc) && !has("N_CASE") && !has("N_CONTROL")) {
    set("N_CASE", rep(hc[["N_CASE"]], nrow(dt)))
    set("N_CONTROL", rep(hc[["N_CONTROL"]], nrow(dt)))
  }
  has_cc <- has("N_CASE") && has("N_CONTROL")
  expected <- if (has_cc) 4 / (1 / dt[["N_CASE"]] + 1 / dt[["N_CONTROL"]])
  ratio <- function(v) {
    stats::median(v, na.rm = TRUE) / stats::median(expected, na.rm = TRUE)
  }
  if (has("N_EFF_HALF") && !has("N_EFF")) {
    full <- 2 * dt[["N_EFF_HALF"]]
    if (check_neff && has_cc && isTRUE(ratio(full) > 1.6)) {
      note("Neff_half column already looks like full Neff (2 x Neff_half = ",
           round(ratio(full), 2), " x expected); not doubled.")
      full <- dt[["N_EFF_HALF"]]
    }
    set("N_EFF", full)
  } else if (has("N_EFF") && check_neff && has_cc) {
    r <- ratio(dt[["N_EFF"]])
    if (isTRUE(r >= 0.4 && r <= 0.6)) {
      note("Neff column is ", round(r, 2), " x the Neff expected from ",
           "case/control counts: treated as half Neff and doubled.")
      set("N_EFF", 2 * dt[["N_EFF"]])
    }
  }
  if (has_cc) {
    if (!has("N_EFF")) set("N_EFF", expected)
    if (!has("N")) set("N", dt[["N_CASE"]] + dt[["N_CONTROL"]])
  }
  if (use_neff && has("N_EFF")) {
    set("N", dt[["N_EFF"]])
    n_type <- "Neff"
  } else if (has("N")) {
    n_type <- "N"
  } else if (!is.null(N)) {
    set("N", rep(N, nrow(dt)))
    n_type <- "user"
  } else {
    n_type <- "none"
  }
  drop(c("N_EFF", "N_EFF_HALF", "N_CASE", "N_CONTROL"))
  if (!is.null(n_filter) && has("N")) {
    cut <- n_filter * stats::quantile(dt[["N"]], 0.9, na.rm = TRUE)
    keep_rows(dt[["N"]] >= cut, "low per-SNP N")
  }

  out_cols <- intersect(c("SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P",
                          "N", "MAF", "INFO"), names(dt))
  dt <- dt[, out_cols, with = FALSE]
  rownames(log) <- NULL
  data.table::setattr(dt, "qc_log", log)
  data.table::setattr(dt, "effect_from", effect_from)
  data.table::setattr(dt, "n_type", n_type)
  data.table::setattr(dt, "notes", notes)
  cm <- attr(x, "colmap")
  if (!is.null(cm)) {
    data.table::setattr(dt, "colmap", cm)
    data.table::setattr(dt, "format", attr(cm, "format"))
  }
  if (verbose) {
    cat("Effect taken from:", effect_from, " | sample size:", n_type, "\n")
    print(log, row.names = FALSE)
  }
  dt
}
