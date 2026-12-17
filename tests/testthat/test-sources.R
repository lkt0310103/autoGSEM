# One test per public resource in the project's column map. Each header is
# written as catalogued (column order is not always known), and `expect`
# lists the column that must be picked for each role.

sources <- list(
  "PGC-MDD2025 tsv" = list(
    source = "PGC_MDD2025",
    header = c("#CHROM", "POS", "ID", "EA", "NEA", "BETA", "SE", "PVAL", "FCAS",
               "FCON", "IMPINFO", "NCAS", "NCON", "NEFF"),
    expect = c(CHR = "#CHROM", BP = "POS", SNP = "ID", A1 = "EA", A2 = "NEA",
               BETA = "BETA", SE = "SE", P = "PVAL", FRQ = "FCON",
               INFO = "IMPINFO", N_CASE = "NCAS", N_CONTROL = "NCON",
               N_EFF = "NEFF")),
  "PGC3 SCZ VCF-tsv" = list(
    source = "PGC3_SCZ",
    header = c("CHROM", "ID", "POS", "A1", "A2", "BETA", "SE", "PVAL", "FCAS",
               "FCON", "IMPINFO", "NEFF", "NCAS", "NCON"),
    expect = c(CHR = "CHROM", SNP = "ID", A1 = "A1", A2 = "A2", BETA = "BETA",
               P = "PVAL", FRQ = "FCON", N_EFF = "NEFF", N_CASE = "NCAS")),
  "PGC-PTSD" = list(
    source = "PGC_PTSD",
    header = c("#CHROM", "POS", "ID", "A1", "A2", "Z", "P", "FREQ", "NEFF"),
    expect = c(SNP = "ID", A1 = "A1", A2 = "A2", Z = "Z", P = "P",
               FRQ = "FREQ", N_EFF = "NEFF")),
  "PGC daner (Neff_half)" = list(
    source = "PGC_daner",
    header = c("CHR", "SNP", "BP", "A1", "A2", "FRQ_A_45396", "FRQ_U_97250",
               "INFO", "OR", "SE", "P", "ngt", "Neff_half", "Nca", "Nco"),
    expect = c(SNP = "SNP", A1 = "A1", A2 = "A2", OR = "OR", SE = "SE",
               P = "P", FRQ = "FRQ_U_97250", INFO = "INFO",
               N_EFF_HALF = "Neff_half", N_CASE = "Nca", N_CONTROL = "Nco")),
  "PGC daner Lam 2019 (Neff)" = list(
    source = "PGC_daner",
    header = c("CHR", "SNP", "BP", "A1", "A2", "FRQ_A_22778", "FRQ_U_35362",
               "INFO", "OR", "SE", "P", "Neff", "Nca", "Nco"),
    expect = c(N_EFF = "Neff", FRQ = "FRQ_U_35362", OR = "OR")),
  "PGC-BIP2024" = list(
    source = "PGC_daner",
    header = c("CHR", "SNP", "BP", "A1", "A2", "OR", "SE", "P", "HRC_FRQ_A1",
               "INFO", "Neff_half"),
    expect = c(FRQ = "HRC_FRQ_A1", N_EFF_HALF = "Neff_half", OR = "OR")),
  "PGC-ADHD2022" = list(
    source = "PGC_daner",
    header = c("CHR", "SNP", "BP", "A1", "A2", "FRQ_A_38691", "FRQ_U_186843",
               "INFO", "OR", "SE", "P", "Nca", "Nco"),
    expect = c(FRQ = "FRQ_U_186843", N_CASE = "Nca", N_CONTROL = "Nco")),
  "iPSYCH-PGC ASD" = list(
    source = "PGC_daner",
    header = c("CHR", "SNP", "BP", "A1", "A2", "INFO", "OR", "SE", "P"),
    expect = c(SNP = "SNP", A1 = "A1", A2 = "A2", OR = "OR", P = "P")),
  "PGC-MDD-diverse (# prefix)" = list(
    source = "PGC_MDD_diverse",
    header = c("#SNP", "#Chromosome", "#Position", "#EA", "#NEA", "#logOR",
               "#SE", "#P", "#EAF", "#Neff"),
    expect = c(SNP = "#SNP", CHR = "#Chromosome", BP = "#Position",
               A1 = "#EA", A2 = "#NEA", BETA = "#logOR", SE = "#SE",
               P = "#P", FRQ = "#EAF", N_EFF = "#Neff")),
  "METAL (Giannakopoulou 2021)" = list(
    source = "METAL",
    header = c("MarkerName", "chr", "pos", "Allele1", "Allele2", "Freq1",
               "Effect", "StdErr", "P.SE", "P.Neff"),
    expect = c(SNP = "MarkerName", A1 = "Allele1", A2 = "Allele2",
               BETA = "Effect", SE = "StdErr", P = "P.SE", FRQ = "Freq1"),
    format = "METAL", ignored = "P.Neff"),
  "BBJ SAIGE (binary)" = list(
    source = "SAIGE_BBJ",
    header = c("SNPID", "CHR", "POS", "Allele1", "Allele2", "AF.Controls",
               "imputationInfo", "BETA", "SE", "p.value", "N"),
    expect = c(SNP = "SNPID", A1 = "Allele2", A2 = "Allele1", BETA = "BETA",
               P = "p.value", FRQ = "AF.Controls", INFO = "imputationInfo",
               N = "N"),
    format = "SAIGE"),
  "BBJ BOLT-LMM (quantitative)" = list(
    source = "BOLT_LMM",
    header = c("SNP", "CHR", "BP", "ALLELE1", "ALLELE0", "A1FREQ", "INFO",
               "BETA", "SE", "P_BOLT_LMM_INF"),
    expect = c(A1 = "ALLELE1", A2 = "ALLELE0", FRQ = "A1FREQ",
               P = "P_BOLT_LMM_INF"),
    format = "BOLT_LMM"),
  "TPMI SAIGE" = list(
    source = "TPMI_SAIGE",
    header = c("MarkerID", "CHR", "POS", "Allele1", "Allele2", "AF_ctrl",
               "imputationInfo", "BETA", "SE", "p.value", "N_case", "N_ctrl",
               "QC"),
    expect = c(SNP = "MarkerID", A1 = "Allele2", A2 = "Allele1",
               FRQ = "AF_ctrl", N_CASE = "N_case", N_CONTROL = "N_ctrl"),
    format = "SAIGE", ignored = "QC"),
  "GBMI" = list(
    source = "GBMI",
    header = c("#CHR", "POS", "REF", "ALT", "rsid", "all_meta_AF",
               "inv_var_meta_beta", "inv_var_meta_sebeta", "inv_var_meta_p",
               "N_case", "N_ctrl", "is_strand_flip", "is_diff_AF_gnomAD"),
    expect = c(CHR = "#CHR", SNP = "rsid", A1 = "ALT", A2 = "REF",
               BETA = "inv_var_meta_beta", SE = "inv_var_meta_sebeta",
               P = "inv_var_meta_p", FRQ = "all_meta_AF",
               N_CASE = "N_case", N_CONTROL = "N_ctrl"),
    ignored = c("is_strand_flip", "is_diff_AF_gnomAD")),
  "FinnGen R13" = list(
    source = "FinnGen",
    header = c("#chrom", "pos", "ref", "alt", "rsids", "nearest_genes", "pval",
               "mlogp", "beta", "sebeta", "af_alt", "af_alt_cases",
               "af_alt_controls"),
    expect = c(CHR = "#chrom", SNP = "rsids", A1 = "alt", A2 = "ref",
               BETA = "beta", SE = "sebeta", P = "pval",
               FRQ = "af_alt_controls")),
  "UKB NMR (van der Meer 2025)" = list(
    source = "UKB_NMR",
    header = c("SNP", "CHR", "BP", "PVAL", "A1", "A2", "N", "BETA", "SE"),
    expect = c(P = "PVAL", N = "N", A1 = "A1")),
  "GSCAN 2022" = list(
    source = "GSCAN",
    header = c("RSID", "CHR", "POS", "EFFECT_ALLELE", "OTHER_ALLELE",
               "AF_1000G", "BETA", "SE", "P", "N"),
    expect = c(SNP = "RSID", A1 = "EFFECT_ALLELE", A2 = "OTHER_ALLELE",
               FRQ = "AF_1000G", N = "N")),
  "SSGAC EA4 (use unadjusted SE/P)" = list(
    source = "SSGAC_EA4",
    header = c("rsID", "Chr", "BP", "Effect_allele", "Other_allele",
               "EAF_HRC", "Beta", "SE", "SE_unadj", "P_unadj", "P"),
    expect = c(SNP = "rsID", A1 = "Effect_allele", BETA = "Beta",
               SE = "SE_unadj", P = "P_unadj", FRQ = "EAF_HRC")),
  "GWAS Catalog SSF (TWB W01/W02)" = list(
    source = "GWAS_SSF",
    header = c("variant_id", "rs_id", "chromosome", "base_pair_location",
               "effect_allele", "other_allele", "effect_allele_frequency",
               "beta", "standard_error", "p_value", "n"),
    expect = c(SNP = "rs_id", BP = "base_pair_location",
               A1 = "effect_allele", SE = "standard_error", P = "p_value",
               N = "n")),
  "GWAS Catalog SSF harmonised (E02)" = list(
    source = "GWAS_SSF",
    header = c("rsid", "chromosome", "base_pair_location", "effect_allele",
               "other_allele", "effect_allele_frequency", "beta",
               "standard_error", "p_value"),
    expect = c(SNP = "rsid", A1 = "effect_allele", BETA = "beta")),
  "KoGES PheWeb" = list(
    source = "KoGES_PheWeb",
    header = c("chrom", "pos", "ref", "alt", "rsids", "pval", "beta",
               "sebeta", "af", "control_af"),
    expect = c(A1 = "alt", A2 = "ref", SNP = "rsids", FRQ = "control_af")),
  "T2DGGI (typo Chromsome)" = list(
    source = "T2DGGI",
    header = c("Chromsome", "Position", "EffectAllele", "NonEffectAllele",
               "EAF", "Beta", "SE", "Pval", "Neff"),
    expect = c(CHR = "Chromsome", BP = "Position", A1 = "EffectAllele",
               A2 = "NonEffectAllele", P = "Pval", N_EFF = "Neff")),
  "DIAMANTE (b37 and hyphens)" = list(
    source = "DIAMANTE",
    header = c("rsID", "chromosome(b37)", "position(b37)", "effect_allele",
               "other_allele", "effect_allele_frequency", "Fixed-effects_beta",
               "Fixed-effects_SE", "Fixed-effects_p-value"),
    expect = c(CHR = "chromosome(b37)", BP = "position(b37)",
               BETA = "Fixed-effects_beta", SE = "Fixed-effects_SE",
               P = "Fixed-effects_p-value")),
  "harmonize.py std" = list(
    source = "harmonize_std",
    header = c("SNP", "CHR", "POS_HG19", "POS_HG38", "EA", "NEA", "BETA", "SE",
               "Z", "P", "N", "EAF", "INFO"),
    expect = c(BP = "POS_HG19", A1 = "EA", BETA = "BETA", Z = "Z", N = "N"))
)

for (nm in names(sources)) {
  src <- sources[[nm]]
  test_that(paste("columns are detected for", nm), {
    cm <- suppressWarnings(detect_columns(src$header))
    expect_equal(unclass(cm)[names(src$expect)], src$expect,
                 ignore_attr = TRUE)
    expect_length(check_required(cm, error = FALSE), 0)
    expect_equal(attr(cm, "format"),
                 if (is.null(src$format)) NA_character_ else src$format)
    if (!is.null(src$ignored)) expect_setequal(attr(cm, "ignored"), src$ignored)
  })
  test_that(paste("source profile is recognised for", nm), {
    expect_equal(as.character(match_source(src$header)), src$source)
    cm <- detect_columns(src$header,
                         col_map = source_col_map(src$source, src$header))
    expect_length(check_required(cm, error = FALSE), 0)
  })
}

test_that("Pan-UKB needs `population` and then picks that ancestry", {
  header <- c("chr", "pos", "ref", "alt", "af_meta", "beta_meta", "se_meta",
              "neglog10_pval_meta", "af_controls_EUR", "af_cases_EUR",
              "beta_EUR", "se_EUR", "neglog10_pval_EUR", "low_confidence_EUR",
              "beta_EAS", "se_EAS", "neglog10_pval_EAS")
  w <- capture_warnings(cm0 <- detect_columns(header))
  expect_match(w, "population", all = FALSE)
  expect_true(length(check_required(cm0, error = FALSE)) > 0)

  cm <- detect_columns(header, population = "EUR")
  expect_equal(unclass(cm)[c("A1", "A2", "BETA", "SE", "LOG10P", "FRQ")],
               c(A1 = "alt", A2 = "ref", BETA = "beta_EUR", SE = "se_EUR",
                 LOG10P = "neglog10_pval_EUR", FRQ = "af_controls_EUR"),
               ignore_attr = TRUE)
  expect_equal(attr(cm, "ignored"), "low_confidence_EUR")
  expect_length(check_required(cm, error = FALSE), 0)
  expect_error(detect_columns(header, population = c("EUR", "EAS")), "single")
  expect_equal(as.character(match_source(header)), "Pan_UKB")
  expect_true(is.na(match_source(header, population = "AFR")))
})
