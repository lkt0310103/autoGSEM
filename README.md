# autoGSEM

<!-- badges: start -->
[![R-CMD-check](https://github.com/lkt0310103/autoGSEM/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/lkt0310103/autoGSEM/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Automated harmonisation of GWAS summary statistics for
[Genomic SEM](https://github.com/GenomicSEM/GenomicSEM): put your files in a
folder, get SNP heritability (h2) and genetic correlations (rg).

* Detects column roles (SNP, alleles, effect, SE, P, N, frequency, INFO) from
  a dictionary covering PGC, BBJ, TPMI, GBMI, FinnGen, Pan-UKB, UKB NMR, GSCAN,
  SSGAC, GWAS Catalog, KoGES, T2DGGI, DIAMANTE, METAL and PLINK headers, plus
  conservative keyword rules
* Recognises SAIGE output (effect allele in `Allele2`), skips `##` preambles,
  reads per-ancestry Pan-UKB columns with `population = "EUR"`
* Converts OR to log(OR), -log10(P) to P, frequency to MAF, case/control
  counts to effective N, and detects PGC Neff columns that hold half of Neff
* QC: invalid P, missing effects, non-SNP alleles, duplicated IDs
* Wraps `GenomicSEM::munge()` and `GenomicSEM::ldsc()` and returns tidy h2 / rg
  tables

## Installation

```r
# install.packages("remotes")
remotes::install_github("GenomicSEM/GenomicSEM")
remotes::install_github("lkt0310103/autoGSEM", build_vignettes = TRUE)
```

## Usage

```r
library(autoGSEM)

res <- gsem_pipeline("my_gwas_folder",
                     hm3 = "ref/w_hm3.snplist",
                     ld  = "ref/eur_w_ld_chr",
                     wld = "ref/eur_w_ld_chr",
                     out_dir = "results")
res$h2
res$rg
```

With a manifest to review first (recommended for many files):

```r
make_manifest("my_gwas_folder", file = "sumstats_manifest.xlsx")
# open in Excel: fix rows marked CHECK, fill n_case / n_control / pop_prev
res <- gsem_pipeline(manifest = "sumstats_manifest.xlsx",
                     hm3 = "ref/w_hm3.snplist",
                     ld  = "ref/eur_w_ld_chr", wld = "ref/eur_w_ld_chr",
                     out_dir = "results")
```

Step by step:

```r
man    <- prepare_sumstats("my_gwas_folder", out_dir = "results")
munged <- run_munge(man, hm3 = "ref/w_hm3.snplist", out_dir = "results")
res    <- run_ldsc(munged, ld = "ref/eur_w_ld_chr", wld = "ref/eur_w_ld_chr",
                   sample.prev = man$sample_prev_hint, out_dir = "results")
```

See `vignette("autoGSEM")` and `?detect_columns`.

## Development

```r
devtools::document()      # build ?help pages from roxygen comments
devtools::test()          # unit tests
covr::report()            # test coverage
devtools::check()         # R CMD check
```
