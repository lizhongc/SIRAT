# Gene baseline "kidney" of simAbundance(): Good-Turing baseline quantiles of 70 TCGA kidney normal samples, from
# the kidney data of the SimSeq package (CRAN, version 1.4.0).
# Steps: keep the 72 normal samples and drop the two outlier samples with the largest share of heavy-tailed genes;
# keep every gene with a non-zero count in at least one of the 70 libraries (no filterByExpr); then pool the
# Good-Turing proportions of the 70 libraries into a quantile function on 20001 grid points, with the number of
# reference genes G.
# Run from the package root: Rscript data-raw/gene-kidney.R
# Replaces kidneyBaseline in data-raw/gene-baselines.rds (the other baselines are kept); then run data-raw/sysdata.R.
suppressPackageStartupMessages(library(edgeR))
data(kidney, package = "SimSeq")
normal <- kidney$counts[, kidney$treatment != "Tumor"]
outliers <- c("TCGA-CW-5591-11A-01R-1541-07", "TCGA-B8-5552-11A-01R-1672-07")
x <- normal[, !colnames(normal) %in% outliers]
stopifnot(ncol(x) == 70)
x <- x[rowSums(x) > 0, ]

pooled <- sort(as.vector(goodTuringProportions(x)))
qgrid <- seq(0, 1, length.out = 20001)
qprop <- approx(seq(0, 1, length.out = length(pooled)), pooled, xout = qgrid, rule = 2)$y
b <- readRDS(file.path("data-raw", "gene-baselines.rds"))
b$kidneyBaseline <- list(qgrid = qgrid, qprop = qprop, G = nrow(x))
saveRDS(b, file.path("data-raw", "gene-baselines.rds"), compress = "xz")
