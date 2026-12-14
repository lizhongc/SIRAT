# Gene baseline "basal" of simAbundance(): Good-Turing baseline quantiles of the three basal-cell libraries of
# GSE227748 (SRR23919857-9; sorted adult mammary epithelium, paired-end), from salmon quantifications against
# GENCODE vM39 summarized to genes by edgeR::catchSalmonGene(). The accession list runs SRR23919859 -> 51, so 57-59
# are the basal samples, as their Krt5/Krt14/Acta2 expression confirms. As for H1975, every gene with a non-zero
# (rounded) count in at least one library is kept.
# Run from the package root: Rscript data-raw/gene-basal.R <salmon folder>
# Replaces basalBaseline in data-raw/gene-baselines.rds (the other baselines are kept); then run data-raw/sysdata.R.
suppressPackageStartupMessages(library(edgeR))
sal <- commandArgs(TRUE)[1]   # the folder holding one salmon output folder per run
y <- catchSalmonGene(sample.dirs = file.path(sal, paste0("SRR239198", 57:59)))
x <- round(y$counts)
x <- x[rowSums(x) > 0, ]
stopifnot(nrow(x) == 34544)

pooled <- sort(as.vector(goodTuringProportions(x)))
qgrid <- seq(0, 1, length.out = 20001)
qprop <- approx(seq(0, 1, length.out = length(pooled)), pooled, xout = qgrid, rule = 2)$y
b <- readRDS(file.path("data-raw", "gene-baselines.rds"))
b$basalBaseline <- list(qgrid = qgrid, qprop = qprop, G = nrow(x))
saveRDS(b, file.path("data-raw", "gene-baselines.rds"), compress = "xz")
