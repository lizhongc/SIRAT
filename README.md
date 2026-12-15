# SIRAT

SIRAT simulates sequencing data from a known truth. It writes either count matrices or gzipped
FASTQ files, and it returns the truth with them: which genes or transcripts change, by how much, and
where every read came from. Use it to test and compare analysis methods.

## What it simulates

| Output | Functions | Data |
|---|---|---|
| Gene counts | `simAbundance()`, `simParams()`, `simCounts()` | bulk RNA-seq count matrix |
| Other counts | `simFrac()`, `simPairCounts()` | fractional counts; paired counts (e.g. two alleles per gene) |
| Transcript design | `makeBaseline()`, `makeDesign()`, `simTPM()`, `simFASTQ()` | differential transcript expression and usage, then FASTQ per sample |
| One bulk library | `simBulk()` | paired-end FASTQ from a transcript FASTA |
| Droplet single-cell | `moleculesFromCounts()`, `loadDroplets()`, `simCells()` | 10x Chromium 3' or Drop-seq FASTQ |
| Bulk ATAC-seq | `atacSampler()`, `simATAC()` | paired-end FASTQ from a genome FASTA and peaks |

Every simulation has three layers:

1. **Expected abundance and known effects.** A baseline (built-in or your own) with group, batch,
   differential expression or differential usage effects.
2. **Biological variation.** Gene-wise dispersions with an optional mean-dispersion trend and noisy
   samples (`simParams()`).
3. **Output.** Counts, or reads through a library and sequencer model: fragment length and coverage
   bias, PCR duplicates and UMIs, Illumina quality profiles with sequencing errors, adapter
   read-through, adapter dimers, optical duplicates and Illumina read names.

## Installation

```r
# install.packages("remotes")
remotes::install_github("lizhongc/SIRAT")
```

SIRAT needs a C compiler and zlib. OpenMP is optional; without it the reads are simulated on one
thread. The built-in salmon quantifications used by `makeBaseline()` are downloaded on first use
from `data-raw/baselines` of this repository and cached.

## Quick start

### Gene counts

```r
library(SIRAT)
group <- factor(rep(c("A", "B"), each = 3))
a <- simAbundance(group, ngenes = 2000, de = list(prop = 0.1, lfc = 2))
x <- simCounts(a, library.size = 2e7)
dim(x$counts)            # 2000 genes x 6 samples
table(a$deVsFirst)       # the truth: which genes are differentially expressed
```

### Reads from one bulk library

```r
fa <- system.file("extdata", "toy-transcripts.fa", package = "SIRAT")
out <- file.path(tempdir(), "s1")
res <- simBulk(fa, expression.levels = c(1, 2, 3), output.prefix = out,
               library.size = 1e4, truth.in.read.names = TRUE)
res                                         # read pairs per transcript
list.files(tempdir(), pattern = "^s1_")     # s1_R1.fastq.gz, s1_R2.fastq.gz
```

Add `duplication.rate` for PCR duplicates, `umi.length` for UMIs, `optical.duplication.rate`,
`adapter.dimer.rate` and `read.names = "illumina"` for the other artefacts.

### A transcript-level experiment

```r
b  <- makeBaseline(assembly = "hg38")      # downloads a built-in quantification once
tp <- simTPM(b, group = rep(c("A", "B"), each = 3), library.size = 3e7)
simFASTQ(tp, transcript.file = "gencode.v50.transcripts.fa.gz",
         output.dir = "sim", nthreads = 8)
```

`simFASTQ()` writes the FASTQ files of each sample to `output.dir`, with a targets table, the true
transcript counts and the design.

### Droplet single-cell

```r
tx <- scanFasta(fa)$TranscriptID
set.seed(1)
bcs <- vapply(1:20, function(i) paste(sample(c("A", "C", "G", "T"), 16, TRUE), collapse = ""), "")
m <- matrix(rpois(20 * length(tx), 5), 20, length(tx), dimnames = list(bcs, tx))
res <- simCells(fa, m, file.path(tempdir(), "cells"), library.size = 5000)
head(res$cells)
```

See `?simATAC` for ATAC-seq.

## Reproducibility and speed

- Set the R seed with `set.seed()` before a call; the same seed and inputs give the same files.
- The read engine is written in C with OpenMP. Use `nthreads` to run in parallel; the output does
  not depend on the number of threads.
- Memory stays bounded whatever the library size: reads are simulated and written in chunks.
- A run that fails or is interrupted (Esc or Ctrl-C) removes the files it created.

## Documentation

`help(package = "SIRAT")` lists every function. Each help page describes the model and the output.
Report problems at <https://github.com/lizhongc/SIRAT/issues>.

## License

GPL-3 (GNU General Public License, version 3 only).
