suppressPackageStartupMessages(library(edgeR))
sal <- commandArgs(TRUE)[1]
y <- catchSalmonGene(sample.dirs = file.path(sal, paste0("SRR396199", c(87:90, 92:95))))
x <- round(y$counts)
x <- x[rowSums(x) > 0, ]
stopifnot(nrow(x) == 34154)

pooled <- sort(as.vector(goodTuringProportions(x)))
qgrid <- seq(0, 1, length.out = 20001)
qprop <- approx(seq(0, 1, length.out = length(pooled)), pooled, xout = qgrid, rule = 2)$y
b <- readRDS(file.path("data-raw", "gene-baselines.rds"))
b$soleusBaseline <- list(qgrid = qgrid, qprop = qprop, G = nrow(x))
saveRDS(b, file.path("data-raw", "gene-baselines.rds"), compress = "xz")
