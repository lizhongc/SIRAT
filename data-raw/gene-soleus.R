# Gene baseline "soleus" of simAbundance(): Good-Turing baseline quantiles of eight soleus libraries of GSE338580
# (28-month-old male C57BL/6 control mice, batch 2, one animal each), from salmon quantifications against GENCODE
# vM39 summarized to genes by edgeR::catchSalmonGene(). SRR39619996 is dropped: lowest depth and complexity, zero
# fraction 0.45 against 0.24-0.37 for the others. As for H1975, every gene with a non-zero (rounded) count in at
# least one library is kept.
# Run from the package root: Rscript data-raw/gene-soleus.R <salmon folder>
# Replaces soleusBaseline in data-raw/gene-baselines.rds (the other baselines are kept); then run data-raw/sysdata.R.
suppressPackageStartupMessages(library(edgeR))
sal <- commandArgs(TRUE)[1]   # the folder holding one salmon output folder per run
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
