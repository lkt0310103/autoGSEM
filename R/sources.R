# Built-in source profiles ("biobank presets").
#
# cols:       role -> column name(s). Alternatives are separated by "|" and
#             tried in order; an alternative starting with "~" is a regular
#             expression on the normalised name (for dynamic names such as
#             PGC FRQ_U_<n>). Names are compared after normalize_colname().
# signature:  normalised names that must all be present for the profile to
#             match a file.
# format:     allele-coding format passed to detect_columns().
# population: default ancestry suffix (Pan-UKB).
# n_filter:   default per-SNP N filter (fraction of the 90th percentile).
# trait_type: "binary", "continuous", "by_counts" (binary when the file has
#             case/control count columns, else continuous) or NA.
# notes:      what the user must check or fill in the manifest.
.sources <- list(
  PGC_MDD2025 = list(
    description = "PGC MDD 2025 tsv (EA/NEA, FCAS/FCON, NCAS/NCON, full NEFF)",
    cols = c(SNP = "ID", CHR = "CHROM", BP = "POS", A1 = "EA", A2 = "NEA",
             BETA = "BETA", SE = "SE", P = "PVAL", FRQ = "FCON|FCAS",
             INFO = "IMPINFO", N_CASE = "NCAS", N_CONTROL = "NCON",
             N_EFF = "NEFF"),
    signature = c("ea", "nea", "pval", "fcon", "ncas", "ncon", "neff"),
    trait_type = "binary",
    notes = "Skip ## lines (automatic)."),
  PGC3_SCZ = list(
    description = "PGC VCF-style tsv, PGC3 SCZ (NEFF holds half of Neff)",
    cols = c(SNP = "ID", CHR = "CHROM", BP = "POS", A1 = "A1", A2 = "A2",
             BETA = "BETA", SE = "SE", P = "PVAL", FRQ = "FCON|FCAS",
             INFO = "IMPINFO", N_EFF_HALF = "NEFF", N_CASE = "NCAS",
             N_CONTROL = "NCON"),
    signature = c("a1", "a2", "pval", "fcon", "impinfo", "neff"),
    trait_type = "binary",
    notes = "NEFF is half of Neff (doubled; checked against NCAS/NCON when present)."),
  PGC_PTSD = list(
    description = "PGC PTSD 2024 (Z only, per-SNP NEFF, ## preamble)",
    cols = c(SNP = "ID", CHR = "CHROM", BP = "POS", A1 = "A1", A2 = "A2",
             Z = "Z", P = "P", FRQ = "FREQ", N_EFF = "NEFF"),
    signature = c("chrom", "id", "a1", "a2", "z", "p", "freq", "neff"),
    trait_type = "binary",
    notes = "A1 as effect allele not confirmed: check the ## header."),
  PGC_daner = list(
    description = "PGC daner (MDD2018, SCZ Lam2019, BIP, ADHD, ASD, OCD, ANX)",
    cols = c(SNP = "SNP", CHR = "CHR", BP = "BP", A1 = "A1", A2 = "A2",
             OR = "OR", SE = "SE", P = "P", INFO = "INFO",
             FRQ = "~^frq_u_[0-9]+$|HRC_FRQ_A1|~^frq_a_[0-9]+$",
             N_EFF_HALF = "Neff_half|Neff", N_CASE = "Nca", N_CONTROL = "Nco"),
    signature = c("snp", "a1", "a2", "or", "se", "p", "info"),
    trait_type = "binary",
    notes = "Neff/Neff_half treated as half Neff and checked against Nca/Nco. Files without Neff or Nca/Nco (e.g. ASD2017) need n_case/n_control."),
  PGC_MDD_diverse = list(
    description = "PGC MDD diverse-ancestry csv (Meng 2024; # prefix possible)",
    cols = c(SNP = "SNP", CHR = "Chromosome", BP = "Position", A1 = "EA",
             A2 = "NEA", BETA = "logOR", SE = "SE", P = "P", FRQ = "EAF",
             N_EFF = "Neff"),
    signature = c("snp", "chromosome", "position", "ea", "nea", "logor",
                  "se", "p", "eaf", "neff"),
    n_filter = 1 / 1.5, trait_type = "binary",
    notes = "Per-SNP Neff varies: n_filter = 1/1.5 by default."),
  METAL = list(
    description = "METAL meta-analysis output (Allele1 = effect allele)",
    cols = c(SNP = "MarkerName", CHR = "chr|CHROM|Chromosome",
             BP = "pos|position|BP", A1 = "Allele1", A2 = "Allele2",
             BETA = "Effect", SE = "StdErr", P = "P.SE|P-value|P",
             FRQ = "Freq1", N = "TotalSampleSize|N|Weight"),
    signature = c("markername", "allele1", "allele2", "effect", "stderr"),
    format = "METAL",
    notes = "Sample size is often only in the documentation."),
  SAIGE_BBJ = list(
    description = "SAIGE, Biobank Japan binary traits (Allele2 = effect allele)",
    cols = c(SNP = "SNPID", CHR = "CHR", BP = "POS", A1 = "Allele2",
             A2 = "Allele1", BETA = "BETA", SE = "SE", P = "p.value",
             FRQ = "AF.Controls|AF_Allele2", INFO = "imputationInfo", N = "N"),
    signature = c("snpid", "allele1", "allele2", "p_value",
                  "imputationinfo", "n"),
    format = "SAIGE", trait_type = "binary",
    notes = "N is the total sample: give n_case/n_control from the paper for effective N."),
  BOLT_LMM = list(
    description = "BOLT-LMM, e.g. Biobank Japan quantitative traits",
    cols = c(SNP = "SNP", CHR = "CHR", BP = "BP", A1 = "ALLELE1",
             A2 = "ALLELE0", FRQ = "A1FREQ", INFO = "INFO", BETA = "BETA",
             SE = "SE", P = "P_BOLT_LMM_INF|P_BOLT_LMM"),
    signature = c("allele1", "allele0", "a1freq"),
    format = "BOLT_LMM", trait_type = "continuous",
    notes = "N is not in the file: fill N."),
  TPMI_SAIGE = list(
    description = "TPMI SAIGE GWAS, binary (phecode) and quantitative traits (Allele2 = effect allele, GRCh38)",
    cols = c(SNP = "MarkerID", CHR = "CHR", BP = "POS", A1 = "Allele2",
             A2 = "Allele1", FRQ = "AF_ctrl|AF_Allele2",
             INFO = "imputationInfo", BETA = "BETA", SE = "SE", P = "p.value",
             N = "N", N_CASE = "N_case", N_CONTROL = "N_ctrl"),
    signature = c("markerid", "allele1", "allele2", "imputationinfo"),
    format = "SAIGE", trait_type = "by_counts",
    notes = "MarkerID is not an rsID (chr_pos_ref_alt, GRCh38): fill rsid_ref with a GRCh38 CHR/BP/rsID table."),
  GBMI = list(
    description = "GBMI inverse-variance meta-analysis (ALT = effect, GRCh38)",
    cols = c(CHR = "CHR", BP = "POS", SNP = "rsid", A1 = "ALT", A2 = "REF",
             BETA = "inv_var_meta_beta", SE = "inv_var_meta_sebeta",
             P = "inv_var_meta_p", FRQ = "all_meta_AF", N_CASE = "N_case",
             N_CONTROL = "N_ctrl"),
    signature = c("ref", "alt", "rsid", "inv_var_meta_beta",
                  "inv_var_meta_sebeta", "inv_var_meta_p"),
    n_filter = 1 / 1.5, trait_type = "binary",
    notes = "Per-SNP N varies up to 34-fold: n_filter = 1/1.5 by default."),
  FinnGen = list(
    description = "FinnGen (alt = effect allele, GRCh38)",
    cols = c(CHR = "chrom", BP = "pos", A2 = "ref", A1 = "alt", SNP = "rsids",
             BETA = "beta", SE = "sebeta", P = "pval",
             FRQ = "af_alt_controls|af_alt"),
    signature = c("chrom", "pos", "ref", "alt", "rsids", "pval", "mlogp",
                  "beta", "sebeta", "af_alt"),
    trait_type = "binary",
    notes = "N is not in the file: n_case/n_control from the FinnGen manifest."),
  Pan_UKB = list(
    description = "Pan-UK Biobank flat files (per-ancestry columns, alt = effect)",
    cols = c(CHR = "chr", BP = "pos", A2 = "ref", A1 = "alt", BETA = "beta",
             SE = "se", LOG10P = "neglog10_pval", FRQ = "af_controls|af"),
    signature = c("chr", "pos", "ref", "alt", "beta", "se", "neglog10_pval"),
    population = "EUR",
    notes = "N is not in the file (Pan-UKB manifest). No rsID column: fill rsid_ref (GRCh37 CHR/BP/rsID table). low_confidence rows are not removed."),
  UKB_NMR = list(
    description = "UKB NMR metabolomics (van der Meer 2025)",
    cols = c(SNP = "SNP", CHR = "CHR", BP = "BP", P = "PVAL", A1 = "A1",
             A2 = "A2", N = "N", BETA = "BETA", SE = "SE"),
    signature = c("snp", "chr", "bp", "pval", "a1", "a2", "n", "beta", "se"),
    trait_type = "continuous",
    notes = "Per-SNP N varies."),
  GSCAN = list(
    description = "GSCAN 2022 (chr prefix, GRCh38)",
    cols = c(SNP = "RSID", CHR = "CHR", BP = "POS", A1 = "EFFECT_ALLELE",
             A2 = "OTHER_ALLELE", FRQ = "AF_1000G", BETA = "BETA", SE = "SE",
             P = "P", N = "N"),
    signature = c("rsid", "chr", "pos", "effect_allele", "other_allele",
                  "af_1000g", "beta", "se", "p", "n"),
    n_filter = 1 / 1.5,
    notes = "Whether N is total N or Neff for SmkInit (binary) is unconfirmed."),
  SSGAC_EA4 = list(
    description = "SSGAC EA4 (use unadjusted SE/P)",
    cols = c(SNP = "rsID", CHR = "Chr", BP = "BP", A1 = "Effect_allele",
             A2 = "Other_allele", FRQ = "EAF_HRC", BETA = "Beta",
             SE = "SE_unadj", P = "P_unadj"),
    signature = c("rsid", "effect_allele", "other_allele", "eaf_hrc", "beta",
                  "se_unadj", "p_unadj"),
    trait_type = "continuous",
    notes = "N is not in the file (765,283 per documentation)."),
  GWAS_SSF = list(
    description = "GWAS Catalog summary-statistics format (GWAS-SSF)",
    cols = c(SNP = "rsid|rs_id|hm_rsid|variant_id", CHR = "chromosome",
             BP = "base_pair_location", A1 = "effect_allele",
             A2 = "other_allele", FRQ = "effect_allele_frequency",
             BETA = "beta", OR = "odds_ratio", SE = "standard_error",
             P = "p_value", N = "n"),
    signature = c("chromosome", "base_pair_location", "effect_allele",
                  "other_allele", "standard_error", "p_value"),
    notes = "n is optional in GWAS-SSF; genome build differs by study."),
  KoGES_PheWeb = list(
    description = "KoGES PheWeb format (alt = effect allele)",
    cols = c(CHR = "chrom", BP = "pos", A2 = "ref", A1 = "alt", SNP = "rsids",
             P = "pval", BETA = "beta", SE = "sebeta", FRQ = "control_af|af"),
    signature = c("chrom", "pos", "ref", "alt", "rsids", "pval", "beta",
                  "sebeta"),
    notes = "N is not in the file: fill N (or n_case/n_control for binary traits)."),
  T2DGGI = list(
    description = "T2DGGI EAS (Suzuki 2024; column name typo Chromsome)",
    cols = c(CHR = "Chromsome", BP = "Position", A1 = "EffectAllele",
             A2 = "NonEffectAllele", FRQ = "EAF", BETA = "Beta", SE = "SE",
             P = "Pval", N_EFF = "Neff"),
    signature = c("chromsome", "position", "effectallele", "noneffectallele",
                  "eaf", "beta", "se", "pval", "neff"),
    n_filter = 1 / 1.5, trait_type = "binary",
    notes = "No rsID column: fill rsid_ref with a CHR/BP/rsID table in the same build."),
  DIAMANTE = list(
    description = "DIAMANTE T2D (Mahajan 2022)",
    cols = c(SNP = "rsID", CHR = "chromosome(b37)", BP = "position(b37)",
             A1 = "effect_allele", A2 = "other_allele",
             FRQ = "effect_allele_frequency", BETA = "Fixed-effects_beta",
             SE = "Fixed-effects_SE", P = "Fixed-effects_p-value"),
    signature = c("rsid", "chromosome_b37", "position_b37", "effect_allele",
                  "other_allele", "fixed_effects_beta", "fixed_effects_se",
                  "fixed_effects_p_value"),
    trait_type = "binary",
    notes = "N is not in the file: n_case/n_control from the paper."),
  harmonize_std = list(
    description = "harmonize.py standard output ({ID}.std.tsv.gz)",
    cols = c(SNP = "SNP", CHR = "CHR", BP = "POS_HG19", A1 = "EA", A2 = "NEA",
             BETA = "BETA", SE = "SE", Z = "Z", P = "P", N = "N", FRQ = "EAF",
             INFO = "INFO"),
    signature = c("snp", "chr", "pos_hg19", "pos_hg38", "ea", "nea", "beta",
                  "se", "z", "p", "n", "eaf", "info"),
    notes = "N is already full Neff for binary traits.")
)

#' Built-in source profiles
#'
#' A source profile describes one biobank or consortium format: which column
#' holds which role, how alleles are coded, and what is usually missing
#' (e.g. FinnGen files carry no sample size). [match_source()] picks a
#' profile from a file header, and [make_manifest()] uses it to pre-fill the
#' manifest.
#'
#' @return A `data.frame` with one row per profile: `source`, `description`,
#'   `format`, `population`, `n_filter`, `trait_type`, `columns` (role =
#'   column name; alternatives separated by `|`, `~` marks a regular
#'   expression), `signature` (normalised names that identify the format) and
#'   `notes`.
#' @examples
#' src <- gsem_sources()
#' src[, c("source", "description")]
#' @export
gsem_sources <- function() {
  na_chr <- function(x) if (is.null(x)) NA_character_ else as.character(x)
  na_num <- function(x) if (is.null(x)) NA_real_ else x
  out <- do.call(rbind, lapply(names(.sources), function(nm) {
    s <- .sources[[nm]]
    data.frame(source = nm, description = s$description,
               format = na_chr(s$format), population = na_chr(s$population),
               n_filter = na_num(s$n_filter), trait_type = na_chr(s$trait_type),
               columns = paste0(names(s$cols), "=", s$cols, collapse = "; "),
               signature = paste(s$signature, collapse = ", "),
               notes = na_chr(s$notes), stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out
}

# Normalised header, optionally with an ancestry suffix stripped.
norm_header <- function(header, population = NULL) {
  norm <- normalize_colname(header)
  if (!is.null(population) && !is.na(population) && population != "") {
    norm <- sub(paste0("_", normalize_colname(population), "$"), "", norm)
  }
  norm
}

#' Resolve a source profile against a file header
#'
#' @param source Profile name (see [gsem_sources()]).
#' @param header Character vector of column names.
#' @param population Optional ancestry suffix; default the profile's.
#' @return A named character vector (role = column name as in the file) for
#'   the roles the header has; usable as `col_map` in [detect_columns()].
#' @examples
#' source_col_map("FinnGen", c("#chrom", "pos", "ref", "alt", "rsids",
#'                             "pval", "beta", "sebeta", "af_alt"))
#' @export
source_col_map <- function(source, header, population = NULL) {
  prof <- get_source(source)
  if (is.null(population)) population <- prof$population
  norm <- norm_header(header, population)
  out <- character(0)
  for (role in names(prof$cols)) {
    for (alt in strsplit(prof$cols[[role]], "|", fixed = TRUE)[[1]]) {
      hit <- if (startsWith(alt, "~")) {
        which(grepl(substring(alt, 2), norm))
      } else {
        which(norm == normalize_colname(alt))
      }
      hit <- hit[!header[hit] %in% out]
      if (length(hit) == 1L) {
        out[role] <- header[hit]
        break
      }
    }
  }
  out
}

get_source <- function(source) {
  if (length(source) != 1L || !source %in% names(.sources)) {
    stop("Unknown source '", source, "'. Known sources: ",
         paste(names(.sources), collapse = ", "), call. = FALSE)
  }
  .sources[[source]]
}

#' Identify the source (biobank / consortium format) of a file header
#'
#' A profile matches when every name in its signature is present. Among the
#' matching profiles, the one whose column map resolves best wins; ties go to
#' the longer (more specific) signature.
#'
#' @param header Character vector of column names (or a `data.frame`).
#' @param population Optional ancestry suffix used for per-ancestry formats.
#' @return The profile name, or `NA_character_` when none matches. Attribute
#'   `scores` holds the fraction of profile columns found for every matching
#'   profile.
#' @examples
#' match_source(c("#chrom", "pos", "ref", "alt", "rsids", "nearest_genes",
#'                "pval", "mlogp", "beta", "sebeta", "af_alt",
#'                "af_alt_cases", "af_alt_controls"))
#' match_source(c("rsid", "a1", "a2", "beta", "p"))
#' @export
match_source <- function(header, population = NULL) {
  if (is.data.frame(header)) header <- names(header)
  scores <- c()
  sig_len <- c()
  for (nm in names(.sources)) {
    prof <- .sources[[nm]]
    pop <- if (is.null(population)) prof$population else population
    if (!all(prof$signature %in% norm_header(header, pop))) next
    cm <- source_col_map(nm, header, pop)
    scores[nm] <- length(cm) / length(prof$cols)
    sig_len[nm] <- length(prof$signature)
  }
  if (!length(scores)) return(structure(NA_character_, scores = scores))
  best <- names(scores)[order(-scores, -sig_len)][1]
  structure(best, scores = scores)
}
