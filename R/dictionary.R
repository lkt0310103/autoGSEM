# Standard column roles used throughout the package, in output order.
.standard_cols <- c(
  "SNP", "CHR", "BP", "A1", "A2", "BETA", "OR", "Z", "SE", "P", "LOG10P",
  "N", "N_EFF", "N_EFF_HALF", "N_CASE", "N_CONTROL", "FRQ", "INFO"
)
# Roles allowed in a dictionary: the standard ones plus IGNORE.
.dict_roles <- c(.standard_cols, "IGNORE")

# Built-in aliases. Order within each role = priority when a file contains
# more than one matching column (the first alias found wins).
# Sources: common software output (PLINK, REGENIE, SAIGE, BOLT-LMM, METAL) and
# the public resources catalogued in the project's column map (PGC daner /
# VCF-tsv, BBJ, TPMI, GBMI, FinnGen, Pan-UKB, GSCAN, SSGAC, GWAS Catalog SSF,
# KoGES PheWeb, T2DGGI, DIAMANTE, UKB NMR).
.default_aliases <- list(
  SNP = c("snp", "rsid", "rs_id", "rsids", "rs", "rs_number", "rs_numbers",
          "snpid", "snp_id", "markername", "marker", "marker_name",
          "variant_id", "variantid", "hm_rsid", "predictor", "id", "variant",
          "markerid"),
  CHR = c("chr", "chrom", "chromosome", "chr_name", "hm_chrom",
          "chromosome_name", "chr_id", "chromosome_b37", "chr_b37",
          "chromsome"),
  BP = c("bp", "pos", "position", "base_pair_location", "genpos", "chr_pos",
         "chr_position", "hm_pos", "pos_b37", "bp_b37", "position_b37",
         "pos_hg19", "bp_hg19", "pos_b38", "bp_hg38", "pos_hg38",
         "physical_position"),
  A1 = c("a1", "effect_allele", "ea", "allele1", "allele_1", "tested_allele",
         "eff_allele", "effectallele", "inc_allele", "risk_allele",
         "coded_allele", "hm_effect_allele", "alt", "alt_allele",
         "alternate_allele"),
  A2 = c("a2", "other_allele", "oa", "nea", "non_effect_allele",
         "noneffect_allele", "noneffectallele", "otherallele", "allele2",
         "allele_2", "allele0", "a0", "dec_allele", "hm_other_allele",
         "non_coded_allele", "ref", "ref_allele"),
  BETA = c("beta", "b", "effect", "effects", "est", "estimate", "effect_size",
           "beta1", "log_odds", "logor", "log_or", "hm_beta",
           "inv_var_meta_beta", "all_inv_var_meta_beta",
           "fixed_effects_beta"),
  OR = c("or", "odds_ratio", "oddsratio", "hm_odds_ratio"),
  Z = c("z", "zscore", "z_score", "zstat", "z_stat", "zstatistic",
        "z_statistic"),
  # Unadjusted SE/P first: SSGAC EA4 ships LDSC-intercept-corrected SE and P,
  # which deflate LDSC h2 and intercept.
  SE = c("se_unadj", "se", "stderr", "std_err", "standard_error",
         "standarderror", "sebeta", "se_beta", "stderrlogor", "log_or_se",
         "inv_var_meta_sebeta", "all_inv_var_meta_sebeta",
         "fixed_effects_se"),
  P = c("p_unadj", "p", "pval", "pvalue", "p_value", "p_val", "p_se",
        "wald_p", "gc_pvalue", "p_bolt_lmm", "p_bolt_lmm_inf",
        "pval_nominal", "inv_var_meta_p", "all_inv_var_meta_p",
        "fixed_effects_p_value"),
  LOG10P = c("log10p", "log10_p", "neg_log10_p", "neglog10p", "neglog10_pval",
             "minus_log10_p", "mlog10p", "mlogp"),
  N = c("n", "n_total", "total_n", "totaln", "totalsamplesize", "samplesize",
        "sample_size", "ncompletesamples", "n_complete_samples", "weight",
        "obs_ct", "nmiss", "n_samples", "nobs"),
  N_EFF = c("neff", "n_eff", "n_effective", "sumneff", "neff_total"),
  N_EFF_HALF = c("neff_half", "neffdiv2", "neff_div2"),
  N_CASE = c("n_case", "n_cases", "ncase", "ncases", "ncas", "cases", "nca",
             "num_cases"),
  N_CONTROL = c("n_control", "n_controls", "ncontrol", "ncontrols", "ncon",
                "n_ctrl", "controls", "nco", "num_controls"),
  # Control-only frequencies first (closest to the population frequency in
  # case/control data), then whole-sample, case-only, then reference panels.
  FRQ = c("fcon", "af_alt_controls", "af_controls", "control_af", "af_ctrl",
          "frq", "freq", "eaf", "effect_allele_frequency",
          "effect_allele_freq", "hm_effect_allele_frequency", "freq1",
          "freq_a1", "a1freq", "a1_freq", "af_allele2", "af_alt", "alt_freq",
          "af", "all_meta_af", "allelefreq", "maf", "fcas", "hrc_frq_a1",
          "eaf_hrc", "af_1000g", "ceuaf"),
  INFO = c("info", "impinfo", "imputationinfo", "imputation_info",
           "info_score", "rsq", "r2"),
  # Recognised but never used: stops keyword rules from mistaking them for
  # P / N / QC-relevant columns (e.g. METAL's P.Neff is a P value, not N).
  IGNORE = c("p_neff", "q_p", "low_confidence", "is_strand_flip",
             "is_diff_af_gnomad", "qc", "direction", "nearest_genes")
)

#' Column-name dictionary used for automatic detection
#'
#' Returns the built-in dictionary that maps the column names found in public
#' GWAS summary statistics (PLINK, REGENIE, BOLT-LMM, METAL, GWAS Catalog,
#' FinnGen, PGC, ...) to the standard roles used by this package.
#'
#' The dictionary covers the column names of PGC (daner, VCF-tsv), BBJ
#' (SAIGE, BOLT-LMM), TPMI, GBMI, FinnGen, Pan-UKB, UKB NMR, GSCAN, SSGAC EA4,
#' GWAS Catalog SSF, KoGES (PheWeb), T2DGGI, DIAMANTE, METAL and PLINK.
#' Allele direction that cannot be told from a name alone (SAIGE puts the
#' effect allele in `Allele2`) is handled by [detect_format()].
#'
#' Matching is done on *normalised* names (see [normalize_colname()]), so
#' `"P-value"`, `"P.value"` and `"p_value"` are the same alias. When a file
#' has several columns matching one role, the alias listed first wins.
#'
#' Standard roles:
#' \describe{
#'   \item{SNP, CHR, BP}{variant ID (rsID), chromosome, base-pair position}
#'   \item{A1, A2}{effect (tested) allele and other allele}
#'   \item{BETA, OR, Z}{effect estimate on beta/log-odds scale, odds ratio,
#'     or Z statistic}
#'   \item{SE}{standard error of BETA (or of log OR)}
#'   \item{P, LOG10P}{P value, or -log10(P)}
#'   \item{N, N_EFF, N_EFF_HALF, N_CASE, N_CONTROL}{sample-size columns}
#'   \item{FRQ}{allele frequency (effect allele or minor allele)}
#'   \item{INFO}{imputation quality}
#'   \item{IGNORE}{known columns that must never be assigned a role, such as
#'     METAL's `P.Neff` (a P value) or QC flags}
#' }
#'
#' @return A `data.frame` with columns `standard`, `alias` and `priority`.
#' @seealso [add_aliases()], [read_dictionary()], [detect_columns()]
#' @examples
#' dict <- gsem_dictionary()
#' head(dict)
#' table(dict$standard)
#' @export
gsem_dictionary <- function() {
  .aliases_to_df(.default_aliases)
}

.aliases_to_df <- function(alias_list) {
  out <- do.call(rbind, lapply(names(alias_list), function(std) {
    a <- normalize_colname(alias_list[[std]])
    data.frame(standard = rep(std, length(a)), alias = a,
               priority = seq_along(a), stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  validate_dictionary(out)
}

#' Add aliases to a dictionary
#'
#' Extends a dictionary with extra column names, for example the headers of
#' a consortium file that the built-in dictionary does not know.
#'
#' @param dict A dictionary, as returned by [gsem_dictionary()].
#' @param standard One standard role, e.g. `"SNP"` or `"P"`, or `"IGNORE"`.
#' @param aliases Character vector of column names to add for that role.
#' @param position `"end"` (default, lowest priority) or `"start"` (highest
#'   priority).
#' @return The updated dictionary.
#' @examples
#' dict <- add_aliases(gsem_dictionary(), "P", c("p_meta", "Pvalue_GC"))
#' tail(dict[dict$standard == "P", ])
#' @export
add_aliases <- function(dict, standard, aliases, position = c("end", "start")) {
  position <- match.arg(position)
  standard <- toupper(standard)
  if (length(standard) != 1L || !standard %in% .dict_roles) {
    stop("`standard` must be one of: ", paste(.dict_roles, collapse = ", "),
         call. = FALSE)
  }
  aliases <- normalize_colname(aliases)
  clash <- dict$alias %in% aliases & dict$standard != standard
  if (any(clash)) {
    stop("Alias(es) already assigned to another role: ",
         paste0(dict$alias[clash], " (", dict$standard[clash], ")",
                collapse = ", "), call. = FALSE)
  }
  aliases <- setdiff(aliases, dict$alias[dict$standard == standard])
  if (length(aliases) == 0L) return(dict)
  old <- dict[dict$standard == standard, , drop = FALSE]
  new <- data.frame(standard = standard, alias = aliases,
                    priority = NA_integer_, stringsAsFactors = FALSE)
  merged <- if (position == "end") rbind(old, new) else rbind(new, old)
  merged$priority <- seq_len(nrow(merged))
  out <- rbind(dict[dict$standard != standard, , drop = FALSE], merged)
  rownames(out) <- NULL
  validate_dictionary(out)
}

#' Read a dictionary from a CSV file
#'
#' The file needs two columns, `standard` and `alias`; row order within a role
#' sets the priority. Use this to keep a project-specific dictionary under
#' version control.
#'
#' @param file Path to a CSV file.
#' @param append If `TRUE` (default), the file's aliases are added to the
#'   built-in dictionary; if `FALSE`, the file is used on its own.
#' @return A dictionary `data.frame`.
#' @examples
#' f <- tempfile(fileext = ".csv")
#' write.csv(data.frame(standard = c("SNP", "P"), alias = c("rsid_b37", "pmeta")),
#'           f, row.names = FALSE)
#' dict <- read_dictionary(f)
#' dict[dict$alias %in% c("rsid_b37", "pmeta"), ]
#' @export
read_dictionary <- function(file, append = TRUE) {
  x <- utils::read.csv(file, stringsAsFactors = FALSE, strip.white = TRUE)
  names(x) <- tolower(names(x))
  if (!all(c("standard", "alias") %in% names(x))) {
    stop("Dictionary file must have columns `standard` and `alias`.",
         call. = FALSE)
  }
  x$standard <- toupper(x$standard)
  if (!append) {
    lst <- split(x$alias, factor(x$standard, levels = unique(x$standard)))
    return(.aliases_to_df(lst))
  }
  dict <- gsem_dictionary()
  for (std in unique(x$standard)) {
    dict <- add_aliases(dict, std, x$alias[x$standard == std])
  }
  dict
}

#' Check that a dictionary is well formed
#'
#' @param dict A dictionary `data.frame`.
#' @return `dict` if valid; otherwise an error.
#' @keywords internal
#' @noRd
validate_dictionary <- function(dict) {
  if (!is.data.frame(dict) || !all(c("standard", "alias") %in% names(dict))) {
    stop("`dict` must be a data.frame with columns `standard` and `alias`.",
         call. = FALSE)
  }
  bad <- setdiff(unique(dict$standard), .dict_roles)
  if (length(bad)) {
    stop("Unknown standard role(s) in dictionary: ", paste(bad, collapse = ", "),
         call. = FALSE)
  }
  dup <- unique(dict$alias[duplicated(dict$alias)])
  if (length(dup)) {
    stop("Alias(es) appear more than once in dictionary: ",
         paste(dup, collapse = ", "), call. = FALSE)
  }
  dict
}
