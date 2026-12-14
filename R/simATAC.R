# Bulk ATAC-seq reads on the read engines of simBulk(). atacSampler() builds the tables that all samples of a design
# share: for every region (a summit on the genome) the Tn5 bounds and the Monte Carlo acceptance table Omega, from
# which the mean acceptance and the window probabilities of any sample follow. simATAC() writes the read pairs of one
# sample from its accessibilities. As in simBulk(), biological variation is the input (the accessibility of each
# region in the sample) and the simulator adds technical variation only.
#
# Model of one fragment of a sample (C, src/atac.c): a source (chrM with mito.fraction; otherwise a region with
# share pi.sig, else the background); for a region, a class, a length of the class and a midpoint offset from the
# summit, drawn from the presets (the class with proposal shares that make the accepted class shares those of the
# preset); for the background or chrM, a length and a uniform position on the intervals of A, C, G, T.
# The fragment is kept with probability proportional to its Tn5 weight at both ends (tn5.bias) and its GC weight
# (gc.bias), and redrawn within its source otherwise, so the sources keep their shares and region i receives
# fragments in proportion to accessibility x Alpha, Alpha the mean acceptance of the region.

atacSampler <- function(genome.file, regions, baseline=NULL, fragment.classes="gm12878", tn5.bias=NULL, window.width=500L, n.proposals=1000L, nthreads=1L)
# The tables of the regions on the genome that every sample of a design shares
{
  genome.file <- .checkFile(genome.file, "genome.file")
  pre <- .atacPreset(fragment.classes, "fragment.classes")

# Regions: chromosome and 1-based summit; ids for the per-region results and the truth in read names
  if(!is.data.frame(regions) || !all(c("chr", "summit") %in% names(regions))) stop("regions must be a data frame with columns chr and summit.")
  K <- nrow(regions)
  if(K == 0L) stop("regions has no rows.")
  chr <- as.character(regions$chr)
  if(anyNA(chr)) stop("regions$chr has missing values.")
  if(any(chr %in% c("chrM", "MT"))) stop("regions must lie on nuclear chromosomes, not on chrM.")
  summit <- regions$summit
  if(!is.numeric(summit) || any(!is.finite(summit)) || any(summit < 1) || any(summit != round(summit)) || any(summit > .Machine$integer.max)) stop("regions$summit must be whole numbers from 1 (1-based positions).")
  summit <- as.integer(summit)
  id <- if(is.null(regions$id)) paste0("region", seq_len(K)) else as.character(regions$id)
  if(anyNA(id) || anyDuplicated(id) || any(id %in% c("background", "chrM")) || any(grepl("[[:space:]:;]", id))) stop("regions$id must be unique, without spaces, ':' or ';', and other than \"background\" and \"chrM\".")
  window.width <- .checkNumber(window.width, "window.width", 2, 1e6, integer=TRUE)
  if(window.width %% 2L) stop("window.width must be even.")
  o <- order(chr, summit)
  near <- which(chr[o][-1] == chr[o][-K] & diff(summit[o]) < window.width)
  if(length(near)) stop("the windows of regions ", o[near[1]], " and ", o[near[1] + 1], " overlap: summits must be at least window.width apart.")
  if(!is.null(baseline)){
    if(!is.numeric(baseline) || length(baseline) != K || any(!is.finite(baseline)) || any(baseline < 0) || all(baseline == 0)) stop("baseline must be NULL or one finite value >= 0 per region, not all zero.")
  }

# Tn5 preference (log2 ratios at offsets -6..6), proposals, threads
  if(!is.null(tn5.bias)){
    if(!identical(tn5.bias, "gm12878")) stop("tn5.bias must be NULL (no preference) or \"gm12878\".")
    tn5.bias <- pre$tn5
  }
  n.proposals <- .checkNumber(n.proposals, "n.proposals", 10, 1e6, integer=TRUE)
  nthreads <- .checkNumber(nthreads, "nthreads", 1, 1024, integer=TRUE)
  seed <- floor(stats::runif(2L) * 2^32)

  chrnames <- unique(chr)
  b <- .Call(C_atacBuild, c(.atacPresetArgs(pre, tn5.bias), list(file=genome.file, chrnames=chrnames, chrid=match(chr, chrnames) - 1L, summit=summit, W=window.width, n=n.proposals, seed=seed, nthreads=nthreads)))

# Background fragments in a window (Proposition bgplace): with e = L - 10 bases between the two counted positions
# and G'(L) placements of length L, 2 insertions with probability (W - e)_+ / G'(L), 1 with 2 min(e, W) / G'(L);
# averaged over the background lengths. rho = share of background insertions that fall in windows.
  L <- seq(pre$length.range[1], pre$length.range[2])
  e <- L - 10
  G <- vapply(L, function(l) sum(pmax(as.double(b$bgint) - l + 1, 0)), 0)
  ok <- G > 0
  psi <- pre$background.length[L]
  Q2 <- sum(psi[ok] * pmax(window.width - e[ok], 0) / G[ok])
  Q1 <- sum(psi[ok] * 2 * pmin(e[ok], window.width) / G[ok])

  A <- NULL
  if(!is.null(baseline)){
    A <- log2(1e6 * baseline / sum(baseline))
    A[baseline == 0] <- min(A[baseline > 0])
  }
  structure(list(genome.file=genome.file, regions=data.frame(id=id, chr=chr, summit=summit, stringsAsFactors=FALSE), window.width=window.width, n.proposals=n.proposals, fragment.classes=fragment.classes, tn5=tn5.bias, omega=b$omega, ml=b$ml, mr=b$mr, hasn=b$hasn, A=A, Q1=Q1, Q2=Q2, rho=K * (Q1 + 2 * Q2) / 2, records=data.frame(name=b$name, length=b$length, stringsAsFactors=FALSE), chrM.length=b$chrm), class="atacSampler")
}

simATAC <- function(sampler, accessibility, output.prefix, library.size=1e5, frip=0.3, mito.fraction=0, gc.bias=NULL, intensity.trend=NULL, quality.profile="novaseqx-150-nextera", simulate.sequencing.error=TRUE, duplication.rate=NULL, pcr.cycles=12L, pcr.efficiency=0.8, pcr.efficiency.sd=0, pcr.error.rate=0, optical.duplication.rate=0, adapter.dimer.rate=0, read.names=c("simple", "illumina"), illumina.header=list(), truth.in.read.names=FALSE, read.order=c("chunk", "global"), molecule.table=FALSE, compress.level=1L, nthreads=1L)
# Simulate the paired-end reads of one bulk ATAC-seq sample and write R1 and R2 FASTQ files
{
  if(!inherits(sampler, "atacSampler")) stop("sampler must be made by atacSampler().")
  output.prefix <- .checkPrefix(output.prefix)
  for(a in c("simulate.sequencing.error", "truth.in.read.names", "molecule.table")) .checkFlag(get(a), a)
  pre <- .atacPreset(sampler$fragment.classes, "fragment.classes")
  K <- nrow(sampler$regions)

# Accessibility of the regions in this sample, library size, FRiP target, chrM share
  if(!is.numeric(accessibility) || length(accessibility) != K) stop("accessibility must be one number per region of the sampler (", K, ").")
  accessibility[is.na(accessibility)] <- 0
  if(any(!is.finite(accessibility)) || any(accessibility < 0)) stop("accessibility must be finite and not negative.")
  library.size <- .checkNumber(library.size, "library.size", 1, 999999999, integer=TRUE)
  frip <- .checkNumber(frip, "frip", 0, 1)
  mito.fraction <- .checkNumber(mito.fraction, "mito.fraction", 0, 0.99)
  if(mito.fraction > 0 && sampler$chrM.length == 0) stop("mito.fraction must be 0: genome.file has no chrM (or MT) record.")

# GC weights at GC = 0, 0.05, ..., 1 (NULL: none), and the intensity trend 2^(s (A - mean A))
  if(!is.null(gc.bias)){
    if(identical(gc.bias, "gm12878")) gc.bias <- pre$gc
    if(!is.numeric(gc.bias) || length(gc.bias) != 21L || any(!is.finite(gc.bias)) || any(gc.bias <= 0)) stop("gc.bias must be NULL, \"gm12878\" or 21 positive weights for GC = 0, 0.05, ..., 1.")
    gc.bias <- as.double(gc.bias / max(gc.bias))
  }
  trend <- rep(1, K)
  if(!is.null(intensity.trend)){
    intensity.trend <- .checkNumber(intensity.trend, "intensity.trend", -10, 10)
    if(is.null(sampler$A)) stop("intensity.trend needs the baseline of atacSampler().")
    trend <- 2^(intensity.trend * (sampler$A - mean(sampler$A)))
  }

# Sample tables (Proposition gcsuff), per class m: G[i, m, kappa] = sum_k gamma[k] Omega[i, m, kappa, k] / n, the
# probability that a proposal of class m in region i is accepted with kappa insertions in its window; their sum over
# kappa is the mean acceptance abar_im of the class.
  gam <- if(is.null(gc.bias)) rep(1, 21) else gc.bias
  G <- array(0, c(K, 4L, 3L))
  for(m in 1:4) for(k in 1:3) G[, m, k] <- as.vector(matrix(sampler$omega[, m, k, ], K, 21) %*% gam) / sampler$n.proposals
  am <- matrix(apply(G, c(1, 2), sum), K, 4)
# Class shares: the accepted fragments of class m have share proportional to pi'_m sum_i a*_i abar_im, so the
# proposal shares pi'_m proportional to pi_m / sum_i a*_i abar_im give the class shares pi_m of the preset exactly.
# Then Alpha = sum_m pi'_m abar_im and P_kappa = sum_m pi'_m G[i, m, kappa] / Alpha.
  astar <- accessibility * trend
  S <- colSums(astar * am)
  if(all(S == 0)) stop("no region has a positive accessibility and acceptance.")
  pim <- ifelse(S > 0, .atacClassShares(pre) / S, 0)
  pim <- pim / sum(pim)
  alpha <- as.vector(am %*% pim)
  P <- vapply(1:3, function(k) as.vector(matrix(G[, , k], K, 4) %*% pim), numeric(K)) / ifelse(alpha > 0, alpha, 1)
  w <- astar * alpha

# Share of region fragments from the FRiP target (Proposition frip): FRiP = pi.sig kbar / 2 + (1 - pi.sig) rho
  kbar <- sum(w * (P[, 2] + 2 * P[, 3])) / sum(w)
  pisig <- (frip - sampler$rho) / (kbar / 2 - sampler$rho)
  if(!(pisig > 0 && pisig <= 1)) stop("frip must be above ", signif(sampler$rho, 3), " (background alone) and at most ", signif(kbar / 2, 3), " (regions alone) for these regions and this sample.")

# Quality profile (Nextera adapter), read names, read-through, dimers and optical duplicates
  qp <- .getQualityProfile(quality.profile)
  if(!is.null(qp$protocol)) stop("quality.profile ", sQuote(qp$name), " is a droplet profile; use a bulk profile with the Nextera adapter.")
  if(!identical(qp$adapter, "nextera")) stop("quality.profile must have the Nextera adapter (ATAC-seq libraries), e.g. \"novaseqx-150-nextera\".")
  qprof <- if(isTRUE(simulate.sequencing.error)) .profileForC(qp) else NULL
  read.names <- match.arg(read.names)
  illum <- if(read.names == "illumina") .illuminaHeader(illumina.header, library.size) else NULL
  rt <- .readThrough(qp$adapter, illum$index)
  adapter.dimer.rate <- .checkNumber(adapter.dimer.rate, "adapter.dimer.rate", 0, 0.5)
  optical.duplication.rate <- .checkNumber(optical.duplication.rate, "optical.duplication.rate", 0, 0.5)

# Library molecules and PCR: active with a duplication rate, the molecule table or the global read order
  read.order <- match.arg(read.order)
  pcr.cycles <- .checkNumber(pcr.cycles, "pcr.cycles", 0, 30, integer=TRUE)
  pcr.efficiency <- .checkNumber(pcr.efficiency, "pcr.efficiency", 0, 1)
  if(pcr.efficiency == 0) stop("pcr.efficiency must be positive.")
  pcr.efficiency.sd <- .checkNumber(pcr.efficiency.sd, "pcr.efficiency.sd", 0, 1)
  pcr.error.rate <- .checkNumber(pcr.error.rate, "pcr.error.rate", 0, 0.1)
  eta <- .pcrBeta(pcr.efficiency, pcr.efficiency.sd, "pcr.efficiency.sd")
  mol <- NULL
  if(!is.null(duplication.rate) || molecule.table || read.order == "global"){
    complexity <- 0
    if(!is.null(duplication.rate)){
      duplication.rate <- .checkNumber(duplication.rate, "duplication.rate", 0, 1)
      if(duplication.rate == 0 || duplication.rate == 1) stop("duplication.rate must be strictly between 0 and 1.")
      complexity <- round(.complexityForDuplication(duplication.rate, library.size, pcr.cycles, pcr.efficiency, eta[1], eta[2]))
    }
    mol <- list(complexity=complexity, cycles=pcr.cycles, eta=pcr.efficiency, eta.a=eta[1], eta.b=eta[2], pcr.err=pcr.error.rate, umi.len=0L, umi.loc=0L, spacer="", global=read.order == "global", table=molecule.table, tmpdir="")
    if(read.order == "global"){
      mol$tmpdir <- .bucketDir()
      on.exit(unlink(mol$tmpdir, recursive=TRUE), add=TRUE)
    }
  }
  nthreads <- .checkNumber(nthreads, "nthreads", 1, 1024, integer=TRUE)
  compress.level <- .checkNumber(compress.level, "compress.level", 0, 9, integer=TRUE)

# The only use of R's RNG: a 64-bit seed for xoshiro256**
  seed <- floor(stats::runif(2L) * 2^32)
  rg <- sampler$regions
  chrnames <- unique(rg$chr)
  s <- .Call(C_simATAC, c(.atacPresetArgs(pre, sampler$tn5), list(file=sampler$genome.file, chrnames=chrnames, chrid=match(rg$chr, chrnames) - 1L, summit=rg$summit, W=sampler$window.width, ml=sampler$ml, mr=sampler$mr, hasn=sampler$hasn, w=as.double(w), pim=as.double(pim), pisig=pisig, pimt=mito.fraction, gcw=gc.bias, srcname=c(rg$id, "background", "chrM"), prefix=output.prefix, qprof=qprof, read.length=qp$length, nfrag=library.size, truth=isTRUE(truth.in.read.names), strand=0, nthreads=nthreads, level=compress.level, optical=optical.duplication.rate, rt=rt, dimer=adapter.dimer.rate, illum=illum, mol=mol, seed=seed)))

  k <- seq_len(K)
  res <- data.frame(RegionID=rg$id, NFragments=s$nreads[k], Accessibility=accessibility, Alpha=alpha, P1=P[, 2], P2=P[, 3], stringsAsFactors=FALSE)
  res$c <- ifelse(res$P1 + res$P2 > 0, (res$P1 + 4 * res$P2) / (res$P1 + 2 * res$P2), NA)
  if(optical.duplication.rate > 0) res$NOptical <- s$noptical[k]
  if(!is.null(mol)){
    res$NMolecules <- s$nmolecules[k]
    res$NObserved <- s$nobserved[k]
    attr(res, "library.complexity") <- if(complexity > 0) complexity else library.size
  }
  attr(res, "background") <- s$nreads[K + 1L]
  attr(res, "chrM") <- s$nreads[K + 2L]
  attr(res, "adapter.dimers") <- s$ndimer
  attr(res, "pi.sig") <- pisig
  res
}

.atacPreset <- function(x, what)
# A built-in ATAC-seq preset by name
{
  if(!is.character(x) || length(x) != 1L || !x %in% names(.atacPresets)) stop(what, " must be one of ", paste(sQuote(names(.atacPresets)), collapse=", "), ".")
  .atacPresets[[x]]
}

.atacClassShares <- function(pre)
# Shares of the four classes among the region fragments of a preset
{
  p <- pre$region.length
  as.vector(tapply(p, findInterval(seq_along(p), pre$class.breaks + 1L) + 1L, sum)) / sum(p)
}

.atacPresetArgs <- function(pre, tn5)
# The preset elements of the lists passed to C_atacBuild and C_simATAC: lengths lmin..lmax, class breaks, length
# weights of region and background fragments, midpoint-offset weights of the four classes on -249..250 (class by
# class), and the log2 Tn5 ratios (4 x 13) or NULL
{
  L <- seq(pre$length.range[1], pre$length.range[2])
  list(lmin=as.integer(pre$length.range[1]), lmax=as.integer(pre$length.range[2]), brk=as.integer(pre$class.breaks), lenw=as.double(pre$region.length[L]), bglenw=as.double(pre$background.length[L]), offw=as.double(pre$offset[-1, ]), tn5=if(is.null(tn5)) NULL else as.double(tn5))
}
