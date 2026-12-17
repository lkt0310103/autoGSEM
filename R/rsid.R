#' Read a position-to-rsID reference table
#'
#' GenomicSEM munge matches variants to HapMap3 by rsID, so files whose IDs
#' are not rsIDs (TPMI `MarkerID`, Pan-UKB and T2DGGI with no rsID column)
#' must be mapped first. The reference gives the rsID for each chromosome and
#' position, in the **same genome build** as the summary statistics (GRCh38
#' for TPMI, GRCh37 for Pan-UKB).
#'
#' Accepted inputs:
#' * a PLINK `.bim` file (no header: CHR, SNP, cM, BP, A1, A2);
#' * any delimited file with a header whose columns are detected with the
#'   package dictionary: chromosome, position and rsID are required; the two
#'   alleles are optional but recommended (they are used to check the match);
#' * a `data.frame` with columns `CHR`, `BP`, `SNP` and optionally `A1`, `A2`.
#'
#' A reference restricted to HapMap3 variants (about 1.2 million) is enough
#' for munge and keeps memory use small.
#'
#' @param ref Path or `data.frame`, see above.
#' @return A `data.table` with `CHR` (character, no `chr` prefix), `BP`,
#'   `SNP` and, when available, `A1`, `A2` (upper case).
#' @seealso [standardize_sumstats()] (argument `rsid_ref`), the `rsid_ref`
#'   column of [make_manifest()].
#' @examples
#' ref <- data.frame(CHR = c("chr1", "1"), BP = c(10352, 20000),
#'                   SNP = c("rs1", "rs2"), A1 = c("t", "A"), A2 = c("TA", "G"))
#' read_rsid_ref(ref)
#' @export
read_rsid_ref <- function(ref) {
  if (is.character(ref) && length(ref) == 1L) {
    if (!file.exists(ref)) stop("rsID reference not found: ", ref, call. = FALSE)
    if (grepl("\\.bim(\\.gz)?$", ref, ignore.case = TRUE)) {
      con <- gzfile(ref, "r")
      first <- readLines(con, n = 1L, warn = FALSE)
      close(con)
      if (length(strsplit(trimws(first), "\\s+")[[1]]) != 6L) {
        stop("A .bim file must have 6 columns.", call. = FALSE)
      }
      # alleles as character: fread would read a column of T/F as logical
      dt <- data.table::fread(fread_path(ref), header = FALSE,
                              colClasses = list(character = c(1, 2, 5, 6)),
                              showProgress = FALSE)
      data.table::setnames(dt, c("CHR", "SNP", "CM", "BP", "A1", "A2"))
    } else {
      header <- names(data.table::fread(fread_path(ref), nrows = 0L,
                                        skip = count_preamble(ref)))
      cm <- detect_columns(header, fuzzy = FALSE, format = "none")
      keep <- cm[intersect(c("CHR", "BP", "SNP", "A1", "A2"), names(cm))]
      dt <- data.table::fread(fread_path(ref), select = unname(unclass(keep)),
                              skip = count_preamble(ref), showProgress = FALSE,
                              colClasses = list(character = unname(unclass(
                                keep[intersect(c("CHR", "SNP", "A1", "A2"),
                                               names(keep))]))))
      data.table::setnames(dt, unname(unclass(keep)), names(keep))
    }
  } else if (is.data.frame(ref)) {
    dt <- data.table::as.data.table(ref)
  } else {
    stop("`ref` must be a file path or a data.frame.", call. = FALSE)
  }
  miss <- setdiff(c("CHR", "BP", "SNP"), names(dt))
  if (length(miss)) {
    stop("rsID reference needs chromosome, position and rsID columns; missing: ",
         paste(miss, collapse = ", "), call. = FALSE)
  }
  cols <- intersect(c("CHR", "BP", "SNP", "A1", "A2"), names(dt))
  if (!all(c("A1", "A2") %in% cols)) cols <- c("CHR", "BP", "SNP")
  out <- data.table::copy(dt[, cols, with = FALSE])
  data.table::set(out, j = "CHR",
                  value = sub("^chr", "", as.character(out[["CHR"]]),
                              ignore.case = TRUE))
  data.table::set(out, j = "BP", value = as.numeric(out[["BP"]]))
  data.table::set(out, j = "SNP", value = as.character(out[["SNP"]]))
  for (a in intersect(c("A1", "A2"), cols)) {
    data.table::set(out, j = a, value = toupper(as.character(out[[a]])))
  }
  out
}

# rsID for each row of `dt` (CHR, BP, A1, A2) from `ref`; NA when not found.
# With alleles in `ref`, the allele pair must match in either order.
lookup_rsid <- function(dt, ref) {
  q <- data.table::data.table(.row = seq_len(nrow(dt)),
                              CHR = as.character(dt[["CHR"]]),
                              BP = as.numeric(dt[["BP"]]),
                              qA1 = dt[["A1"]], qA2 = dt[["A2"]])
  r <- data.table::copy(ref)
  data.table::setnames(r, "SNP", "rsid")
  m <- merge(q, r, by = c("CHR", "BP"), all = FALSE, sort = FALSE)
  if (all(c("A1", "A2") %in% names(m))) {
    ok <- (m[["qA1"]] == m[["A1"]] & m[["qA2"]] == m[["A2"]]) |
      (m[["qA1"]] == m[["A2"]] & m[["qA2"]] == m[["A1"]])
    m <- m[ok]
  }
  m <- m[!duplicated(m[[".row"]])]
  out <- rep(NA_character_, nrow(dt))
  out[m[[".row"]]] <- m[["rsid"]]
  out
}
