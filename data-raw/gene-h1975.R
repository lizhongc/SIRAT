# Gene baseline "H1975" of simAbundance(): Good-Turing baseline quantiles of the three Illumina H1975 libraries of
# GSE172421 (SRR14286057-9), from salmon quantifications against GENCODE hg38 v50 summarized to genes by
# edgeR::catchSalmonGene(). Every gene with a non-zero count in at least one library is kept (no filterByExpr), so
# the profile keeps the low-abundance genes and simulated counts are as sparse as the real ones when G is the number
# of reference genes. Salmon counts are fractional and goodTuringProportions() needs integers, so they are rounded
# first.
# Run from the package root: Rscript data-raw/gene-h1975.R <salmon folder>
# Replaces h1975Baseline in data-raw/gene-baselines.rds (the other baselines are kept); then run data-raw/sysdata.R.
suppressPackageStartupMessages(library(edgeR))
sal <- commandArgs(TRUE)[1]   # the folder holding one salmon output folder per run
y <- catchSalmonGene(sample.dirs = file.path(sal, c("SRR14286057", "SRR14286058", "SRR14286059")))
x <- round(y$counts)
x <- x[rowSums(x) > 0, ]
stopifnot(nrow(x) == 34794)

pooled <- sort(as.vector(goodTuringProportions(x)))
qgrid <- seq(0, 1, length.out = 20001)
qprop <- approx(seq(0, 1, length.out = length(pooled)), pooled, xout = qgrid, rule = 2)$y
b <- readRDS(file.path("data-raw", "gene-baselines.rds"))
b$h1975Baseline <- list(qgrid = qgrid, qprop = qprop, G = nrow(x))
saveRDS(b, file.path("data-raw", "gene-baselines.rds"), compress = "xz")
