# autoGSEM 0.0.0.9003

Fixes from the first real run (39 files: BBJ, KoGES, TPMI).

* `.bgz` files are now read correctly on Windows: the temporary `.gz` alias
  is a copy there, because Windows reports a symlink's size as 0 and
  `fread()` then saw an empty file.
* `TPMI_SAIGE` profile now matches TPMI quantitative-trait files too
  (`N`, `AF_Allele2`, no `N_case` / `N_ctrl`); trait type follows from the
  presence of case/control columns.
* New position-to-rsID mapping: `read_rsid_ref()`, `standardize_sumstats(rsid_ref = )`
  and the manifest column `rsid_ref` (path to a `.bim` or CHR/BP/rsID table
  in the file's build). Allele pairs are checked in either order; variants
  not found are dropped. References are read once per run.
* `make_manifest()` guesses `trait_type = "continuous"` when a file has no
  OR, case/control or Neff columns (with a note) instead of asking.
* Trait names drop the `.auto` (BBJ) and `.saige` (TPMI) suffixes.

# autoGSEM 0.0.0.9002

## Manifest workflow
* `make_manifest()` scans files, recognises the source, detects columns and
  writes a reviewable `.xlsx` or `.csv` with one row per file and a `status`
  column (`OK` / `CHECK: ...`).
* `read_manifest()` validates an edited manifest.
* `prepare_from_manifest()` processes it: filled `col_*` cells are used as
  given; rows without them are detected from their `source`.
* `gsem_pipeline(manifest = )` runs everything from a manifest and takes
  `sample.prev` / `population.prev` from it.

## Source profiles
* `gsem_sources()`, `match_source()`, `source_col_map()`: 20 built-in
  profiles (PGC MDD2025 / PGC3 SCZ / PTSD / daner / MDD-diverse, METAL,
  SAIGE (BBJ), BOLT-LMM, TPMI, GBMI, FinnGen, Pan-UKB, UKB NMR, GSCAN,
  SSGAC EA4, GWAS-SSF, KoGES PheWeb, T2DGGI, DIAMANTE, harmonize.py output),
  each with column map, allele coding, default N filter, trait type and
  notes on what must be filled in.

## Other
* `list_sumstats()` skips `*manifest.csv` / `*manifest.xlsx`.
* `readxl` and `writexl` added to Suggests.

# autoGSEM 0.0.0.9001

Dictionary and QC updated from the column map of 23 public resources
(PGC daner / VCF-tsv / PTSD, BBJ SAIGE and BOLT-LMM, TPMI, GBMI, FinnGen,
Pan-UKB, UKB NMR, GSCAN, SSGAC EA4, GWAS Catalog SSF, KoGES, T2DGGI, DIAMANTE,
METAL).

## Column detection
* New aliases, e.g. `NCAS`/`NCON`, `N_ctrl`, `imputationInfo`,
  `inv_var_meta_*`, `Fixed-effects_*`, `chromosome(b37)`, `Chromsome`,
  `NonEffectAllele`, `neglog10_pval`, `P.SE`, `MarkerID`.
* Priorities: `SE_unadj` / `P_unadj` before `SE` / `P` (SSGAC EA4);
  control-only frequencies (`FCON`, `af_alt_controls`, `AF.Controls`, ...)
  before whole-sample, case-only and reference-panel frequencies.
* New `IGNORE` role: `P.Neff` (a P value, not N), `Q_P`, QC flags
  (`low_confidence`, `is_strand_flip`, `is_diff_AF_gnomAD`, `QC`).
* `detect_format()`: recognises SAIGE (effect allele = `Allele2`), METAL and
  BOLT-LMM; `detect_columns(format = )` applies the SAIGE allele mapping.
* `detect_columns(population = "EUR")` for per-ancestry columns (Pan-UKB).

## Reading
* `##` preambles and a stray `character(0)` line are skipped.
* `.bgz` read directly; `.zst` gives a clear error; `#NA` read as missing.
* PGC daner `FRQ_A_<n>` / `FRQ_U_<n>` headers give case/control totals.

## Standardisation
* `check_neff`: Neff columns at 0.4-0.6x the case/control expectation are
  doubled; `Neff_half` columns already at full Neff are not doubled.
* `n_case` / `n_control` (per file in `prepare_sumstats()`) for files with
  only total N or no N.
* `n_filter` drops variants with low per-SNP N.
* Multi-ID cells keep the first ID; `chr` prefix removed; warning when most
  IDs are not rsIDs.
* Effect falls back row by row: BETA, then log(OR), then Z.
* Manifest gains `format` and `notes` columns.

# autoGSEM 0.0.0.9000

* First version: dictionary-based column detection, QC, batch preparation,
  GenomicSEM munge/ldsc wrappers, h2/rg extraction, pipeline.
