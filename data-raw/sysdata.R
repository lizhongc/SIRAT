nm <- c("novaseqx-150", "novaseqx-150-nextera", "novaseqx-100", "novaseq6000-100", "nextseq500-81", "nextseq2000-66", "novaseq-10x", "novaseq-10x-v2", "novaseq-10x-nuclei", "nextseq-dropseq")
.qualityProfiles <- lapply(setNames(nm, nm), function(n) {
	p <- readRDS(file.path("data-raw", paste0("profile-", n, ".rds")))
	class(p) <- "qualityProfile"
	p
})
.atacPresets <- list(gm12878=readRDS(file.path("data-raw", "atac-gm12878.rds")))
invisible(list2env(readRDS(file.path("data-raw", "gene-baselines.rds")), environment()))
save(.qualityProfiles, .atacPresets, basalBaseline, h1975Baseline, kidneyBaseline, soleusBaseline, file="R/sysdata.rda", compress="xz")
cat("R/sysdata.rda written:", file.size("R/sysdata.rda"), "bytes\n")
