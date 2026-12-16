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
