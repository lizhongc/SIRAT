# simBulk(): check the arguments, prepare the fragment-length weights and the molecule and
# Illumina options, and call the C engine, which reads the FASTA file once and does all sampling
# with xoshiro256**, seeded from R's random number generator. The argument names follow
# Rsubread::simReads.

# Presets of simBulk(gc.bias = ...): weights of fragments with GC 0, 0.05, ..., 1, measured on 30 public libraries as
# observed / expected fragments (expected: all starts of the same length on the same single-isoform transcript), pooled
# by dataset; the ends (GC below 0.25, above 0.8), barely observed, carry the last measured value. "mild": the median of
# four datasets (blood and Nextera NovaSeq X, mouse NextSeq 2000, brain NovaSeq 6000); "strong": brain NovaSeq X.
.gcPresets <- list(mild=c(rep(0.47, 6), 0.74, 0.81, 0.91, 0.92, 0.92, 0.97, 1, 0.92, 0.83, 0.77, rep(0.61, 5)),
                   strong=c(rep(0.12, 6), 0.25, 0.54, 0.9, 0.99, 1, 0.94, 0.81, 0.62, 0.41, 0.27, 0.21, rep(0.06, 4)))

simBulk <- function(transcript.file, expression.levels, output.prefix, library.size=1e5, quality.profile="novaseqx-150", simulate.sequencing.error=TRUE, strandedness=0, fragment.length=c("short", "medium", "long"), fragment.length.min=20L, fragment.length.max=NULL, fragment.length.mean=NULL, fragment.length.sd=NULL, fragment.length.family=c("lognormal", "gamma"), degradation.rate=0, gc.bias=NULL, duplication.rate=NULL, pcr.cycles=12L, pcr.efficiency=0.8, pcr.efficiency.sd=0, pcr.error.rate=0, umi.length=0L, umi.location=c("I1", "R1", "R2", "header"), umi.spacer="", optical.duplication.rate=0, adapter.dimer.rate=0, adapter=c("profile", "truseq", "nextera"), background=NULL, read.names=c("simple", "illumina"), illumina.header=list(), truth.in.read.names=FALSE, simplify.transcript.names=FALSE, read.order=c("chunk", "global"), molecule.table=FALSE, compress.level=1L, nthreads=1L)
# Simulate paired-end transcript reads and write R1 and R2 FASTQ files
{
# Files
  transcript.file <- .checkFile(transcript.file, "transcript.file")
  output.prefix <- .checkPrefix(output.prefix)
  for(a in c("simulate.sequencing.error", "truth.in.read.names", "simplify.transcript.names", "molecule.table")) .checkFlag(get(a), a)

# Expression levels and library size (read names hold a 9-digit read number)
  if(!is.numeric(expression.levels)) stop("expression.levels must be a numeric vector.")
  expression.levels[is.na(expression.levels)] <- 0
  if(any(!is.finite(expression.levels)) || any(expression.levels < 0)) stop("expression.levels must be finite and not negative.")
  if(all(expression.levels == 0)) stop("expression.levels are all zero.")
# named levels are put in the order of the FASTA file (one more pass over it)
  if(!is.null(names(expression.levels))){
    tx <- suppressMessages(scanFasta(transcript.file, simplify.transcript.names))$TranscriptID
    if(length(tx) != length(expression.levels) || !setequal(tx, names(expression.levels))) stop("The names of expression.levels must be the transcript names of transcript.file.")
    expression.levels <- expression.levels[tx]
  }
  library.size <- .checkNumber(library.size, "library.size", 1, 999999999, integer=TRUE)

# Quality profile (built-in name or estimated): it fixes the read length and the adapter, unless adapter replaces it
  qp <- .getQualityProfile(quality.profile)
  adapter <- match.arg(adapter)
  if(adapter != "profile") qp$adapter <- adapter
  if(!is.null(qp$protocol)) stop("quality.profile ", sQuote(qp$name), " is a droplet profile (protocol ", qp$protocol, "); use it with simCells().")
  read.length <- qp$length
  qprof <- if(isTRUE(simulate.sequencing.error)) .profileForC(qp) else NULL
  strandedness <- .checkNumber(strandedness, "strandedness", -1, 1)

# Fragment lengths: a log-normal or gamma shape whose parameters are solved so that the lengths
# drawn on min..max have the requested (realised) mean and sd. Log-normal weights are passed to C;
# the gamma weights are computed in C. The maximum, mean and sd default to those of the
# fragment.length preset.
  fragment.length.min <- .checkNumber(fragment.length.min, "fragment.length.min", 1, 1e6, integer=TRUE)
  pre <- .fragmentPresets[[match.arg(fragment.length)]]
  if(is.null(fragment.length.max)) fragment.length.max <- pre[["max"]]
  if(is.null(fragment.length.mean)) fragment.length.mean <- pre[["mean"]]
  if(is.null(fragment.length.sd)) fragment.length.sd <- pre[["sd"]]
  fragment.length.max <- .checkNumber(fragment.length.max, "fragment.length.max", fragment.length.min, 1e6, integer=TRUE)
  fragment.length.mean <- .checkNumber(fragment.length.mean, "fragment.length.mean", 1, Inf)
  fragment.length.sd <- .checkNumber(fragment.length.sd, "fragment.length.sd", 0, Inf)
  if(fragment.length.sd == 0) stop("fragment.length.sd must be positive.")
  fragment.length.family <- match.arg(fragment.length.family)
  g <- .realisedParams(fragment.length.family, fragment.length.mean, fragment.length.sd, fragment.length.min, fragment.length.max)
  fragment.length.mean <- g[["mean"]]
  fragment.length.sd <- g[["sd"]]
  wlen <- NULL
  if(fragment.length.family == "lognormal") wlen <- .fragWeights("lognormal", fragment.length.mean, fragment.length.sd, fragment.length.min, fragment.length.max)

# Coverage bias: degradation rate per kb and GC weights at GC = 0, 0.05, ..., 1
  degradation.rate <- .checkNumber(degradation.rate, "degradation.rate", 0, 100)
  # every start weight of a fragment of length f is at most exp(-delta f); past exp(-700) the effective lengths
  # leave the range of normal doubles and reach 0, which would look like transcripts shorter than fragment.length.min
  if(degradation.rate / 1000 * fragment.length.min > 700) stop("degradation.rate x fragment.length.min is too large: with ", degradation.rate, " per kb, a fragment of ", fragment.length.min, " bases or more is captured with probability below exp(-700). Lower degradation.rate or fragment.length.min (their product, per kb, must be at most 700000).")
  if(!is.null(gc.bias)){
    if(is.character(gc.bias)){
      if(length(gc.bias) != 1L || !gc.bias %in% names(.gcPresets)) stop("gc.bias must be NULL, \"mild\", \"strong\" or 21 positive weights for GC = 0, 0.05, ..., 1.")
      gc.bias <- .gcPresets[[gc.bias]]
    }
    if(!is.numeric(gc.bias) || length(gc.bias) != 21L || any(!is.finite(gc.bias)) || any(gc.bias <= 0)) stop("gc.bias must be 21 positive weights for GC = 0, 0.05, ..., 1.")
    gc.bias <- as.double(gc.bias / max(gc.bias))
  }

# Read names: @R<number>, or Illumina (Casava 1.8) names with the fields of illumina.header
  read.names <- match.arg(read.names)
  illum <- if(read.names == "illumina") .illuminaHeader(illumina.header, library.size) else NULL

# Adapter read-through after a short insert (with the sample indexes when given as sequences),
# adapter dimers and optical duplicates
  rt <- .readThrough(qp$adapter, illum$index)
  adapter.dimer.rate <- .checkNumber(adapter.dimer.rate, "adapter.dimer.rate", 0, 0.5)
  optical.duplication.rate <- .checkNumber(optical.duplication.rate, "optical.duplication.rate", 0, 0.5)

# Library molecules, PCR and UMIs: active when a duplication rate, a UMI, the
# molecule table or the global read order is requested; otherwise every read pair is its own molecule
  umi.location <- match.arg(umi.location)
  read.order <- match.arg(read.order)
  umi.length <- .checkNumber(umi.length, "umi.length", 0, 32, integer=TRUE)
  if(!is.character(umi.spacer) || length(umi.spacer) != 1L || !grepl("^[ACGTN]*$", umi.spacer)) stop("umi.spacer must be a string of A, C, G, T or N.")
  if(umi.length == 0L && nchar(umi.spacer) > 0L) stop("umi.spacer needs a UMI (umi.length > 0).")
  pcr.cycles <- .checkNumber(pcr.cycles, "pcr.cycles", 0, 30, integer=TRUE)
  pcr.efficiency <- .checkNumber(pcr.efficiency, "pcr.efficiency", 0, 1)
  if(pcr.efficiency == 0) stop("pcr.efficiency must be positive.")
  pcr.efficiency.sd <- .checkNumber(pcr.efficiency.sd, "pcr.efficiency.sd", 0, 1)
  pcr.error.rate <- .checkNumber(pcr.error.rate, "pcr.error.rate", 0, 0.1)
# Beta(a, b) with mean pcr.efficiency and sd pcr.efficiency.sd
  eta <- .pcrBeta(pcr.efficiency, pcr.efficiency.sd, "pcr.efficiency.sd")
  if(umi.length > 0L && umi.location %in% c("R1", "R2") && read.length - umi.length - nchar(umi.spacer) < 1L) stop("The read is too short to hold the inline UMI and spacer.")
  mol <- NULL
  if(!is.null(duplication.rate) || umi.length > 0L || molecule.table || read.order == "global"){
    complexity <- 0
    if(!is.null(duplication.rate)){
      duplication.rate <- .checkNumber(duplication.rate, "duplication.rate", 0, 1)
      if(duplication.rate == 0 || duplication.rate == 1) stop("duplication.rate must be strictly between 0 and 1.")
      complexity <- round(.complexityForDuplication(duplication.rate, library.size, pcr.cycles, pcr.efficiency, eta[1], eta[2]))
    }
    mol <- list(complexity=complexity, cycles=pcr.cycles, eta=pcr.efficiency, eta.a=eta[1], eta.b=eta[2], pcr.err=pcr.error.rate, umi.len=umi.length, umi.loc=match(umi.location, c("I1", "R1", "R2", "header")) - 1L, spacer=umi.spacer, global=read.order == "global", table=molecule.table, tmpdir="")
    if(read.order == "global"){
      mol$tmpdir <- .bucketDir()
      on.exit(unlink(mol$tmpdir, recursive=TRUE), add=TRUE)
    }
  }

# Background reads (intronic, intergenic, rRNA) from a background FASTA: shares of library.size, weights per record
  bg <- if(is.null(background)) NULL else .readBackground(background, transcript.file, expression.levels)

# Threads and compression
  nthreads <- .checkNumber(nthreads, "nthreads", 1, 1024, integer=TRUE)
  compress.level <- .checkNumber(compress.level, "compress.level", 0, 9, integer=TRUE)

# The only use of R's RNG: a 64-bit seed for xoshiro256**, as two 32-bit halves
  seed <- floor(stats::runif(2L) * 2^32)

  s <- .Call(C_simBulk, list(file=transcript.file, expr=as.double(expression.levels), prefix=output.prefix, qprof=qprof, read.length=read.length, fmin=fragment.length.min, fmax=fragment.length.max, fmean=fragment.length.mean, fsd=fragment.length.sd, wlen=wlen, simplify=isTRUE(simplify.transcript.names), truth=isTRUE(truth.in.read.names), strand=strandedness, nfrag=library.size, nthreads=nthreads, seed=seed, level=compress.level, degr=degradation.rate / 1000, gcw=gc.bias, illum=illum, optical=optical.duplication.rate, rt=rt, dimer=adapter.dimer.rate, mol=mol, bg=if(is.null(bg)) NULL else bg[c("file", "weight", "group", "share")]))

# Records: the transcripts, then the background records
  nt <- length(s$name) - length(bg$id)
  tx <- seq_len(nt)
# Expressed transcripts whose sequence repeats that of another expressed transcript
  total.dup <- sum(duplicated(s$first[tx][s$nreads[tx] > 0L]))
  if(total.dup) warning(total.dup, " expressed transcripts have the same sequence as another expressed transcript; scanFasta() lists them.")

  res <- data.frame(TranscriptID=s$name[tx], Length=s$length[tx], NReads=s$nreads[tx], stringsAsFactors=FALSE)
  if(degradation.rate > 0 || !is.null(gc.bias)) res$EffectiveLength <- s$efflen[tx]
  if(optical.duplication.rate > 0) res$NOptical <- s$noptical[tx]
  attr(res, "adapter.dimers") <- s$ndimer
  if(!is.null(mol)){
    res$NMolecules <- s$nmolecules[tx]
    res$NObserved <- s$nobserved[tx]
    attr(res, "library.complexity") <- if(complexity > 0) complexity else library.size
  }
  if(!is.null(bg)){
    b <- nt + seq_along(bg$id)
    bres <- data.frame(ID=bg$id, source=bg$source, Length=bg$length, NReads=s$nreads[b], stringsAsFactors=FALSE)
    if(optical.duplication.rate > 0) bres$NOptical <- s$noptical[b]
    if(!is.null(mol)){
      bres$NMolecules <- s$nmolecules[b]
      bres$NObserved <- s$nobserved[b]
    }
    attr(res, "background") <- bres
  }
  res
}

.illuminaHeader <- function(h, library.size)
# The Illumina name fields, checked and completed with defaults, as the list passed to C
{
  fields <- c("instrument", "run", "flowcell", "index", "lanes")
  if(!is.list(h) || (length(h) && (is.null(names(h)) || !all(names(h) %in% fields)))) stop("illumina.header must be a list with elements among instrument, run, flowcell, index and lanes.")
  h <- utils::modifyList(list(instrument="SIRAT", run=1L, flowcell="FC00001", index="1", lanes=1L), h)
  pattern <- c(instrument="^[A-Za-z0-9_-]{1,50}$", flowcell="^[A-Za-z0-9_-]{1,50}$", index="^[A-Za-z0-9+]{1,50}$")
  allowed <- c(instrument="letters, digits, '_' or '-'", flowcell="letters, digits, '_' or '-'", index="letters, digits or '+'")
  for(k in names(pattern)) if(!is.character(h[[k]]) || length(h[[k]]) != 1L || !grepl(pattern[[k]], h[[k]])) stop("illumina.header$", k, " must be 1-50 ", allowed[[k]], ".")
  h$run <- .checkNumber(h$run, "illumina.header$run", 1, .Machine$integer.max, integer=TRUE)
  h$lanes <- .checkNumber(h$lanes, "illumina.header$lanes", 1, 8, integer=TRUE)
  if(h$lanes > library.size) stop("illumina.header$lanes cannot exceed library.size.")
  h[fields]
}
