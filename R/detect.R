#' Normalise column names for matching
#'
#' Lower-cases, trims, drops leading `#`, and collapses every run of
#' non-alphanumeric characters into a single underscore, so that
#' `"#CHROM"`, `"P-value"` and `"Allele 1"` become `"chrom"`, `"p_value"`
#' and `"allele_1"`.
#'
#' @param x Character vector of column names.
#' @return Character vector of the same length.
#' @examples
#' normalize_colname(c("#CHROM", "P-value", "Allele 1", "P.value"))
#' @export
normalize_colname <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x <- sub("^#+", "", x)
  x <- gsub("[^a-z0-9]+", "_", x)
  gsub("^_+|_+$", "", x)
}

# Keyword rules, used only for columns that no dictionary alias matched.
# Each role has an `include` regex and an optional `exclude` regex, both
# applied to normalised names.
.fuzzy_rules <- list(
  SNP  = list(include = "rsid|^snp|marker"),
  CHR  = list(include = "^chr|chrom"),
  BP   = list(include = "^pos|^bp|position"),
  A1   = list(include = "effect_allele$|tested_allele|^ea_"),
  A2   = list(include = "other_allele|non_?effect_allele"),
  BETA = list(include = "^beta|_beta$"),
  OR   = list(include = "^or_|_or$|odds_ratio"),
  SE   = list(include = "^se_|_se$|stderr|std_err|standard_error"),
  P    = list(include = "^p_|^pval|_pval$|_p$|p_value"),
  N    = list(include = "^n_|samplesize|sample_size",
              exclude = "case|control|eff|^nca|^nco"),
  # PGC files carry FRQ_A_<ncase> and FRQ_U_<ncontrol>: prefer controls.
  FRQ  = list(include = "^frq|freq|^maf|^eaf|^af_", prefer = "^frq_u"),
  INFO = list(include = "info|^rsq")
)
# Columns describing heterogeneity / direction are never auto-assigned.
.fuzzy_global_exclude <- "het|i2|direction|chisq|(^|_)q($|_)"

# Software / resource formats whose allele direction cannot be read from the
# column names alone. `all` and `any` are tested on normalised names; `preset`
# maps roles to normalised names and is applied before the dictionary.
.format_rules <- list(
  SAIGE = list(
    all = c("allele1", "allele2"),
    any = c("imputationinfo", "af_allele2", "ac_allele2", "af_controls",
            "af_ctrl", "markerid", "is_spa", "is_spa_test", "p_value_nospa"),
    preset = c(A1 = "allele2", A2 = "allele1"),
    note = "SAIGE: BETA refers to Allele2, so Allele2 is the effect allele."
  ),
  METAL = list(
    all = c("markername", "allele1", "allele2"),
    any = c("stderr", "p_se", "direction", "hetisq", "weight", "zscore"),
    preset = NULL,
    note = "METAL: Allele1 is the effect allele."
  ),
  BOLT_LMM = list(
    all = c("allele1", "allele0"),
    any = c("p_bolt_lmm", "p_bolt_lmm_inf", "a1freq"),
    preset = NULL,
    note = "BOLT-LMM: ALLELE1 is the effect allele."
  )
)

#' Recognise software formats with unusual allele coding
#'
#' Some formats use the same column names with different meanings. The main
#' trap is `Allele1` / `Allele2`: in METAL `Allele1` is the effect allele, in
#' SAIGE (e.g. Biobank Japan binary traits, TPMI) `Allele2` is. This function
#' recognises the format from its characteristic columns so that
#' [detect_columns()] can apply the right allele mapping.
#'
#' Rules:
#' \describe{
#'   \item{SAIGE}{`Allele1` + `Allele2` + one of `imputationInfo`,
#'     `AF_Allele2`, `AC_Allele2`, `AF.Controls`, `AF_ctrl`, `MarkerID`,
#'     `Is.SPA`; A1 = `Allele2`, A2 = `Allele1`}
#'   \item{METAL}{`MarkerName` + `Allele1` + `Allele2` + one of `StdErr`,
#'     `P.SE`, `Direction`, `HetISq`, `Weight`, `Zscore`; dictionary default}
#'   \item{BOLT_LMM}{`ALLELE1` + `ALLELE0` + one of `P_BOLT_LMM(_INF)`,
#'     `A1FREQ`; dictionary default}
#' }
#'
#' @param header Character vector of column names (or a `data.frame`).
#' @return The format name (`"SAIGE"`, `"METAL"`, `"BOLT_LMM"`), or
#'   `NA_character_` when none matches.
#' @examples
#' detect_format(c("SNPID", "CHR", "POS", "Allele1", "Allele2", "AF.Controls",
#'                 "imputationInfo", "BETA", "SE", "p.value", "N"))
#' detect_format(c("MarkerName", "Allele1", "Allele2", "Effect", "StdErr", "P.SE"))
#' detect_format(c("rsid", "effect_allele", "other_allele", "beta", "p"))
#' @export
detect_format <- function(header) {
  if (is.data.frame(header)) header <- names(header)
  norm <- normalize_colname(header)
  for (fmt in names(.format_rules)) {
    r <- .format_rules[[fmt]]
    if (all(r$all %in% norm) && any(r$any %in% norm)) return(fmt)
  }
  NA_character_
}

#' Detect column roles in a summary-statistics header
#'
#' Matches each column of a GWAS summary-statistics header to a standard role
#' in four steps:
#'
#' 1. **User mapping** -- anything in `col_map` is taken as given.
#' 2. **Format preset** -- if [detect_format()] recognises a format with
#'    unusual allele coding (SAIGE), its allele mapping is applied.
#' 3. **Dictionary** -- exact match of the normalised name against
#'    [gsem_dictionary()] (or your own `dict`). If several columns match one
#'    role, the alias with the highest priority wins and the others are
#'    reported. Columns listed under `IGNORE` are never used.
#' 4. **Keywords** (`fuzzy = TRUE`) -- for roles still unassigned, a
#'    conservative keyword rule is tried on the remaining columns. A keyword
#'    match is only accepted when it is unique, and heterogeneity columns
#'    (`het`, `I2`, `direction`, ...) are never used.
#'
#' @param header Character vector of column names (or a `data.frame`, whose
#'   names are used).
#' @param dict Dictionary from [gsem_dictionary()].
#' @param col_map Optional named character vector forcing roles, e.g.
#'   `c(A1 = "Allele2", A2 = "Allele1")`. Names are standard roles; values are
#'   column names exactly as they appear in the file. Overrides the format
#'   preset.
#' @param fuzzy Use keyword rules for columns the dictionary missed?
#' @param population Optional population suffix for files that carry one set
#'   of columns per ancestry, e.g. Pan-UKB's `beta_EUR`, `se_EUR`,
#'   `neglog10_pval_EUR`: with `population = "EUR"` those are matched as
#'   `beta`, `se`, `neglog10_pval`.
#' @param format `"auto"` (default) to recognise the format with
#'   [detect_format()], `"none"` to skip format presets, or a format name.
#' @param verbose Print the mapping?
#' @return A named character vector (names = standard roles, values =
#'   original column names) of class `gsem_colmap`, with attributes `method`
#'   (how each role was matched), `format`, `unused` (columns left
#'   unassigned), `ignored` (columns matched to `IGNORE`) and `duplicates`.
#' @seealso [check_required()], [detect_format()]
#' @examples
#' detect_columns(c("MarkerName", "Allele1", "Allele2", "Effect", "StdErr",
#'                  "P-value", "Weight", "Freq1"))
#'
#' # SAIGE output is recognised and its allele direction applied
#' detect_columns(c("SNPID", "Allele1", "Allele2", "BETA", "SE", "p.value",
#'                  "imputationInfo"))
#'
#' # Pan-UKB: pick one ancestry
#' detect_columns(c("chr", "pos", "ref", "alt", "beta_meta", "beta_EUR",
#'                  "se_EUR", "neglog10_pval_EUR", "af_EUR"),
#'                population = "EUR")
#' @export
detect_columns <- function(header, dict = gsem_dictionary(), col_map = NULL,
                           fuzzy = TRUE, population = NULL, format = "auto",
                           verbose = FALSE) {
  if (is.data.frame(header)) header <- names(header)
  header <- as.character(header)
  if (!length(header)) stop("`header` is empty.", call. = FALSE)
  dict <- validate_dictionary(dict)
  norm <- normalize_colname(header)
  if (!is.null(population)) {
    if (length(population) != 1L || is.na(population) || population == "") {
      stop("`population` must be a single suffix such as \"EUR\".",
           call. = FALSE)
    }
    suffix <- paste0("_", normalize_colname(population), "$")
    norm <- sub(suffix, "", norm)
  }

  map <- character(0)
  method <- character(0)

  # 1. user mapping
  if (!is.null(col_map)) {
    if (is.null(names(col_map)) || any(names(col_map) == "")) {
      stop("`col_map` must be a named character vector, e.g. c(SNP = \"rsid\").",
           call. = FALSE)
    }
    names(col_map) <- toupper(names(col_map))
    bad_role <- setdiff(names(col_map), .standard_cols)
    if (length(bad_role)) {
      stop("Unknown role(s) in `col_map`: ", paste(bad_role, collapse = ", "),
           call. = FALSE)
    }
    missing_col <- setdiff(col_map, header)
    if (length(missing_col)) {
      stop("Column(s) in `col_map` not found in file: ",
           paste(missing_col, collapse = ", "), call. = FALSE)
    }
    map[names(col_map)] <- col_map
    method[names(col_map)] <- "user"
  }

  # 2. format preset
  fmt <- if (identical(format, "auto")) {
    detect_format(header)
  } else if (identical(format, "none")) {
    NA_character_
  } else {
    if (!format %in% names(.format_rules)) {
      stop("`format` must be \"auto\", \"none\" or one of: ",
           paste(names(.format_rules), collapse = ", "), call. = FALSE)
    }
    format
  }
  if (!is.na(fmt)) {
    preset <- .format_rules[[fmt]]$preset
    for (role in setdiff(names(preset), names(map))) {
      col <- header[norm == preset[[role]] & !header %in% map]
      if (length(col) == 1L) {
        map[role] <- col
        method[role] <- paste0("format:", fmt)
      }
    }
  }

  # 3. exact dictionary match
  ignored <- header[norm %in% dict$alias[dict$standard == "IGNORE"] &
                      !header %in% map]
  dupes <- list()
  for (std in setdiff(.standard_cols, names(map))) {
    d <- dict[dict$standard == std, , drop = FALSE]
    d <- d[order(d$priority), , drop = FALSE]
    hits <- which(norm %in% d$alias & !header %in% map)
    if (!length(hits)) next
    rank <- match(norm[hits], d$alias)
    hits <- hits[order(rank)]
    map[std] <- header[hits[1]]
    method[std] <- "dictionary"
    if (length(hits) > 1L) dupes[[std]] <- header[hits[-1]]
  }

  # 4. keyword rules
  if (fuzzy) {
    free <- !header %in% c(map, ignored) &
      !grepl(.fuzzy_global_exclude, norm)
    candidates <- list()
    for (std in setdiff(names(.fuzzy_rules), names(map))) {
      rule <- .fuzzy_rules[[std]]
      ok <- free & grepl(rule$include, norm)
      if (!is.null(rule$exclude)) ok <- ok & !grepl(rule$exclude, norm)
      if (any(ok)) candidates[[std]] <- header[ok]
    }
    claimed <- unlist(candidates, use.names = FALSE)
    multi_role <- unique(claimed[duplicated(claimed)])
    for (std in names(candidates)) {
      cand <- setdiff(candidates[[std]], multi_role)
      pref <- .fuzzy_rules[[std]]$prefer
      if (length(cand) > 1L && !is.null(pref)) {
        best <- cand[grepl(pref, normalize_colname(cand))]
        if (length(best) == 1L) cand <- best
      }
      if (length(cand) == 1L) {
        map[std] <- cand
        method[std] <- "keyword"
      } else if (length(cand) > 1L) {
        warning("Several columns look like ", std, " (",
                paste(cand, collapse = ", "),
                "); none was used. Set it with `col_map`",
                if (is.null(population)) " or `population`", ".",
                call. = FALSE)
      }
    }
  }

  ord <- intersect(.standard_cols, names(map))
  out <- structure(map[ord], method = method[ord], format = fmt,
                   unused = setdiff(header, c(map, ignored)),
                   ignored = ignored, duplicates = dupes,
                   class = c("gsem_colmap", "character"))
  if (verbose) print(out)
  out
}

#' @export
print.gsem_colmap <- function(x, ...) {
  m <- attr(x, "method")
  fmt <- attr(x, "format")
  cat("<gsem_colmap>", length(x), "column(s) detected")
  if (!is.null(fmt) && !is.na(fmt)) cat(" | format:", fmt)
  cat("\n")
  if (length(x)) {
    tab <- data.frame(role = names(x), column = unclass(x), matched_by = m,
                      row.names = NULL, stringsAsFactors = FALSE)
    print(tab, row.names = FALSE)
  }
  if (!is.null(fmt) && !is.na(fmt)) cat("  ", .format_rules[[fmt]]$note, "\n")
  dup <- attr(x, "duplicates")
  for (std in names(dup)) {
    cat("  note: also matched ", std, " but not used: ",
        paste(dup[[std]], collapse = ", "), "\n", sep = "")
  }
  ig <- attr(x, "ignored")
  if (length(ig)) cat("  ignored:", paste(ig, collapse = ", "), "\n")
  un <- attr(x, "unused")
  if (length(un)) cat("  unused:", paste(un, collapse = ", "), "\n")
  invisible(x)
}

#' Check that the columns needed for munging were found
#'
#' Genomic SEM needs a variant ID, both alleles, a signed effect and a P
#' value. This function reports which of those groups are missing.
#'
#' @param colmap A `gsem_colmap` from [detect_columns()].
#' @param error If `TRUE` (default), stop when something is missing.
#' @param file Optional file name used in the error message.
#' @return Invisibly, a character vector of missing requirements (empty when
#'   everything is present).
#' @examples
#' cm <- detect_columns(c("rsid", "effect_allele", "other_allele", "beta", "p"))
#' check_required(cm)
#' @export
check_required <- function(colmap, error = TRUE, file = NULL) {
  roles <- names(colmap)
  need <- list(
    "SNP (or CHR + BP)" = "SNP" %in% roles || all(c("CHR", "BP") %in% roles),
    "A1 (effect allele)" = "A1" %in% roles,
    "A2 (other allele)" = "A2" %in% roles,
    "effect (BETA, OR or Z)" = any(c("BETA", "OR", "Z") %in% roles),
    "P (or LOG10P)" = any(c("P", "LOG10P") %in% roles)
  )
  missing <- names(need)[!unlist(need)]
  if (length(missing) && error) {
    where <- if (is.null(file)) "" else paste0(" in ", basename(file))
    stop("Required column(s) not detected", where, ": ",
         paste(missing, collapse = "; "),
         ". Set them with `col_map`, add aliases with add_aliases(), or ",
         "for per-ancestry columns (e.g. beta_EUR) set `population`.",
         call. = FALSE)
  }
  invisible(missing)
}
