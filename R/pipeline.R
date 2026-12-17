#' From raw summary statistics to h2 and rg in one call
#'
#' Runs [prepare_sumstats()] -> [run_munge()] -> [run_ldsc()] and writes
#' `h2.tsv` and `rg.tsv` to `out_dir`.
#'
#' If `sample.prev` is not given, traits for which effective N was used and
#' whose `population.prev` is given get `sample.prev = 0.5` (the GenomicSEM
#' recommendation for summed effective N), so their h2 is on the liability
#' scale; all other traits stay on the observed scale.
#'
#' @inheritParams prepare_sumstats
#' @inheritParams run_munge
#' @inheritParams run_ldsc
#' @param input Summary-statistics files or one folder. Give either `input`
#'   or `manifest`.
#' @param manifest A manifest (path or `data.frame`, see [make_manifest()]).
#'   Columns, sample sizes and prevalences then come from the manifest, via
#'   [prepare_from_manifest()]; `sample.prev` / `population.prev` default to
#'   its `sample_prev` / `pop_prev` columns.
#' @param ... Further arguments to `GenomicSEM::ldsc()`.
#' @return An object of class `gsem_pipeline`: a list with `manifest`,
#'   `munged` (paths), `ldsc` (a `gsem_ldsc` object), `h2` and `rg`.
#' @examples
#' \dontrun{
#' # with a reviewed manifest
#' make_manifest("my_gwas_folder", file = "sumstats_manifest.xlsx")
#' # ... fill in sample sizes and prevalences in Excel, then:
#' res <- gsem_pipeline(manifest = "sumstats_manifest.xlsx",
#'                      hm3 = "ref/w_hm3.snplist",
#'                      ld = "ref/eur_w_ld_chr", wld = "ref/eur_w_ld_chr",
#'                      out_dir = "results")
#'
#' # or fully automatic
#' res <- gsem_pipeline("my_gwas_folder",
#'                      hm3 = "ref/w_hm3.snplist",
#'                      ld = "ref/eur_w_ld_chr", wld = "ref/eur_w_ld_chr",
#'                      out_dir = "results")
#' res$h2
#' res$rg
#' }
#' @export
gsem_pipeline <- function(input = NULL, hm3, ld, wld,
                          out_dir = "autoGSEM_output", trait.names = NULL,
                          sample.prev = NULL, population.prev = NULL,
                          N = NULL, n_case = NULL, n_control = NULL,
                          population = NULL, format = "auto",
                          info.filter = 0.9, maf.filter = 0.01,
                          dict = gsem_dictionary(), col_map = NULL,
                          fuzzy = TRUE, use_neff = TRUE, check_neff = TRUE,
                          n_filter = NULL, snps_only = TRUE, overwrite = FALSE,
                          verbose = TRUE, manifest = NULL, ...) {
  if (is.null(input) == is.null(manifest)) {
    stop("Give either `input` (files or a folder) or `manifest`.",
         call. = FALSE)
  }
  if (!is.null(manifest)) {
    manifest <- prepare_from_manifest(manifest, out_dir = out_dir,
                                      dict = dict, use_neff = use_neff,
                                      check_neff = check_neff,
                                      snps_only = snps_only,
                                      overwrite = overwrite, verbose = verbose)
    if (is.null(population.prev)) population.prev <- manifest$pop_prev
    if (is.null(sample.prev)) {
      sample.prev <- ifelse(is.na(population.prev), NA_real_,
                            manifest$sample_prev)
    }
  } else {
    manifest <- prepare_sumstats(input, out_dir = out_dir,
                                 trait.names = trait.names, dict = dict,
                                 col_map = col_map, N = N, n_case = n_case,
                                 n_control = n_control,
                                 population = population, format = format,
                                 fuzzy = fuzzy, use_neff = use_neff,
                                 check_neff = check_neff, n_filter = n_filter,
                                 snps_only = snps_only, overwrite = overwrite,
                                 verbose = verbose)
  }
  if (verbose) message("Munging ", nrow(manifest), " trait(s) ...")
  munged <- run_munge(manifest, hm3 = hm3, info.filter = info.filter,
                      maf.filter = maf.filter, out_dir = out_dir)

  k <- nrow(manifest)
  if (!is.null(population.prev) && length(population.prev) != k) {
    stop("`population.prev` needs one value per trait (NA for continuous ",
         "traits).", call. = FALSE)
  }
  if (is.null(sample.prev)) {
    hint <- manifest$sample_prev_hint
    pp <- if (is.null(population.prev)) rep(NA_real_, k) else population.prev
    sample.prev <- ifelse(is.na(pp), NA_real_, hint)
    if (verbose && any(!is.na(sample.prev))) {
      message("Using sample.prev = 0.5 for effective-N trait(s): ",
              paste(manifest$trait[!is.na(sample.prev)], collapse = ", "))
    }
    no_pp <- !is.na(hint) & is.na(pp)
    if (verbose && any(no_pp)) {
      message("Effective N used for: ",
              paste(manifest$trait[no_pp], collapse = ", "),
              ". Give `population.prev` for liability-scale h2 ",
              "(sample.prev = 0.5 is then set automatically).")
    }
  }
  if (verbose) message("Running LD score regression ...")
  res <- run_ldsc(munged, ld = ld, wld = wld, trait.names = manifest$trait,
                  sample.prev = sample.prev, population.prev = population.prev,
                  out_dir = out_dir, ...)

  utils::write.table(res$h2, file.path(out_dir, "h2.tsv"), sep = "\t",
                     quote = FALSE, row.names = FALSE)
  if (!is.null(res$rg)) {
    utils::write.table(res$rg, file.path(out_dir, "rg.tsv"), sep = "\t",
                       quote = FALSE, row.names = FALSE)
  }
  structure(list(manifest = manifest, munged = munged, ldsc = res,
                 h2 = res$h2, rg = res$rg),
            class = "gsem_pipeline")
}

#' @export
print.gsem_pipeline <- function(x, ...) {
  cat("<gsem_pipeline>\n\nInput files:\n")
  print(x$manifest[, c("trait", "n_input", "n_clean", "effect_from", "n_type")],
        row.names = FALSE)
  cat("\n")
  print(x$ldsc, ...)
  invisible(x)
}
