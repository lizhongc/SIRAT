# data-raw

Inputs and scripts of the package data. Not part of the package tarball (`.Rbuildignore`).

- `sysdata.R` assembles `R/sysdata.rda` from the quality profiles (`profile-*.rds`), the ATAC-seq presets
  (`atac-gm12878.rds`) and the gene baselines of `simAbundance()` (`gene-baselines.rds`, made by `gene-*.R`).
  Run from the package root: `Rscript data-raw/sysdata.R`.
- `baselines/` holds the built-in salmon quantifications of `makeBaseline()`. They are not installed with the
  package: `makeBaseline()` downloads the one it needs from
  `https://raw.githubusercontent.com/lizhongc/SIRAT/main/data-raw/baselines/` and checks its md5 (table
  `.builtin` in `R/baselineTx.R`). A file here is never changed or deleted, since installed versions of the
  package download it by name; a new or corrected quantification gets a new file name and a new row in `.builtin`.
