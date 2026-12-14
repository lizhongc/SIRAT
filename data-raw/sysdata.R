# Assemble R/sysdata.rda from the built-in quality profiles, ATAC-seq presets and gene baselines in this folder. The droplet profiles
# carry their protocol ("10x-v3", "10x-v2" or "dropseq"), which simCells() takes the read-1 layout from.
# The profiles were estimated with estimateQualityProfile() and calibrated against the genome (bulk
# profiles) or given the start distribution and TSO rate of their library (droplet profiles).
# The ATAC-seq presets of atacSampler() and simATAC() (fragment lengths of region and background fragments,
# midpoint offsets by class, Tn5 preference, GC weights) were measured on five public ENCODE GM12878 libraries.
# The four gene baselines of simAbundance() (basalBaseline, h1975Baseline, kidneyBaseline, soleusBaseline) are in
# gene-baselines.rds, made by the gene-*.R scripts.
# Run from the package root: Rscript data-raw/sysdata.R
nm <- c("novaseqx-150", "novaseqx-150-nextera", "novaseqx-100", "novaseq6000-100", "nextseq500-81", "nextseq2000-66", "novaseq-10x", "novaseq-10x-v2", "novaseq-10x-nuclei", "nextseq-dropseq")
# The profile files were saved with an earlier class name; the profiles get the class "qualityProfile" here.
.qualityProfiles <- lapply(setNames(nm, nm), function(n) {
  p <- readRDS(file.path("data-raw", paste0("profile-", n, ".rds")))
  class(p) <- "qualityProfile"
  p
})
.atacPresets <- list(gm12878=readRDS(file.path("data-raw", "atac-gm12878.rds")))
invisible(list2env(readRDS(file.path("data-raw", "gene-baselines.rds")), environment()))
save(.qualityProfiles, .atacPresets, basalBaseline, h1975Baseline, kidneyBaseline, soleusBaseline, file="R/sysdata.rda", compress="xz")
cat("R/sysdata.rda written:", file.size("R/sysdata.rda"), "bytes\n")
