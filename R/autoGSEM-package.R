#' autoGSEM: automated harmonisation of GWAS summary statistics for Genomic SEM
#'
#' The package turns a folder of GWAS summary statistics with heterogeneous
#' column names into SNP heritability (h2) and genetic correlation (rg)
#' estimates from 'GenomicSEM'.
#'
#' The workflow has four layers, each usable on its own:
#'
#' 1. **Column detection** -- [gsem_dictionary()], [detect_columns()]
#' 2. **Reading and QC** -- [read_sumstats()], [standardize_sumstats()]
#' 3. **Batch preparation** -- [list_sumstats()], [prepare_sumstats()]
#' 4. **Genomic SEM** -- [run_munge()], [run_ldsc()], [extract_h2()],
#'    [extract_rg()]
#'
#' [gsem_pipeline()] chains all four layers in one call.
#'
#' @keywords internal
"_PACKAGE"

# Lets data.table's `[` work inside the package without importing all of it.
.datatable.aware <- TRUE
