# SIRAT

Simulation of sequencing data from a known truth, as count matrices or as gzipped FASTQ files.

A simulation has three layers:

1. **Expected abundance and known effects**: `simAbundance()` for genes (group and batch effects on a
   built-in or given baseline); `makeBaseline()` and `makeDesign()` for transcripts (differential
   transcript expression and usage).
2. **Biological variation**: `simParams()` (gene-wise dispersions, trend, noisy samples; PCR for counts).
3. **Output**
   - counts: `simCounts()`, `simFrac()`, `simPairCounts()`;
   - reads: `simTPM()` + `simFASTQ()` (a transcript-level design), `simBulk()` (one bulk RNA-seq
     library), `simCells()` (droplet single-cell: 10x Chromium 3', Drop-seq), `simATAC()` (bulk ATAC-seq).

The read engine is written in C with OpenMP; for a given seed its output does not depend on the number
of threads.

## Installation

```r
# install.packages("remotes")
remotes::install_github("lizhongc/SIRAT")
```

The package needs a C compiler and zlib. The built-in salmon quantifications used by `makeBaseline()`
are downloaded on first use from `data-raw/baselines` of this repository.

## Example

```r
library(SIRAT)
group <- rep(c("A", "B"), each = 3)
a <- simAbundance(group, ngenes = 2000)
counts <- simCounts(a)$counts

fa <- system.file("extdata", "toy-transcripts.fa", package = "SIRAT")
res <- simBulk(fa, expression.levels = c(1, 2, 3), output.prefix = file.path(tempdir(), "s1"),
               library.size = 1e4)
```

## License

GPL-3 (GNU General Public License, version 3 only).
