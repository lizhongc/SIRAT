# The simulation, in three steps:
#   1. makeBaseline() (baseline.R) gives the per-transcript baseline
#      (TranscriptID, GeneID, Baseline, EffectiveLength);
#   2. simTPM() turns it into a transcripts x samples TPM matrix with the DTE / DTU
#      truth (design.R) and biological variation (variation.R);
#   3. simFASTQ() passes that TPM matrix to simBulk() and writes the FASTQ files
#      and the truth tables.

# .checkBaseline: validate a baseline data frame and normalise Baseline to sum to one.
.checkBaseline <- function(b) {
  b <- as.data.frame(b, stringsAsFactors = FALSE)
  need <- c("TranscriptID", "GeneID", "Baseline")
  if (!all(need %in% names(b)))
    stop("baseline must be a data frame with columns ", paste(need, collapse = ", "),
         " (see makeBaseline())")
  if (anyDuplicated(b$TranscriptID))
    stop("baseline has duplicated TranscriptID values")
  if (!is.numeric(b$Baseline) || anyNA(b$Baseline) || any(b$Baseline < 0) ||
      sum(b$Baseline) <= 0)
    stop("'Baseline' values must be non-negative with a positive sum")
  b$Baseline <- b$Baseline / sum(b$Baseline)
  rownames(b) <- NULL
  b
}

# simTPM: simulate transcript-level TPM for a multi-group experiment with a
# configurable DTE / DTU structure. Per-group means are the baseline times the
# category effects (each column rescaled to 1e6); every sample then gets biological
# variation (a gamma draw with the dispersion of simParams()) and is rescaled to 1e6,
# since simBulk adds only technical variation. The log2 effects of the expression cases
# (DTE, DTEDTU) are centred on the midpoint of their range across the groups (a gene
# changed by l in one group: +l/2 there, -l/2 in every other group), so every group total
# stays close to the others and the rescaling to TPM hardly shifts the null transcripts;
# the usage cases (DTU, DTUswap) act on the reference group. The effects against the
# reference are as designed either way.
#
# Arguments:
#   baseline   data frame with TranscriptID, GeneID, Baseline (TPM scale; normalised
#              here) and optionally EffectiveLength (needed for a dispersion trend), as
#              returned by makeBaseline(). Its rows are the simulated transcripts.
#   group      factor (or vector) of sample groups, one entry per sample; the first
#              level is the reference.
#   de         the DE design, either per case, list(DTE = list(prop, lfc, dist),
#              DTU = ..., DTUswap = ..., DTEDTU = ...) as for makeDesign(), drawn
#              independently for each non-reference level; or a design data frame
#              (GeneID, level, case, lfc, isoform), e.g. from makeDesign(), used as it is.
#   params     biological variation: a simParams() list (a plain list is completed by
#              simParams()); unit sets one gene-wise factor per transcript or per gene.
#              PCR (duplication.rate) is not allowed: the PCR of reads is set in simFASTQ().
#   library.size    library size (read pairs) per sample, one value or one per sample. Used
#              for the expected counts of a dispersion trend and by simFASTQ().
# Returns an object of class "simTPM": a list with
#   tpm                transcripts (baseline rows) x samples; columns sum to 1e6.
#   mean               noise-free TPM per group (transcripts x group levels).
#   phi                dispersions (transcripts x samples).
#   group              the group factor.
#   baseline           the baseline data frame, Baseline normalised.
#   design             the design: one row per DE gene and non-reference level.
#   lfc                log2 effect of each transcript in each group against the baseline
#                      (transcripts x levels, before the rescaling to TPM; 0 if
#                      unexpressed); centred across the groups for DTE / DTEDTU genes.
#   lfcVsFirst         transcripts x non-reference levels: log2 effect against the
#                      reference group (before the rescaling to TPM; 0 if unexpressed).
#   deVsFirst          lfcVsFirst != 0, the truth of each comparison with the reference.
#   gene.status        transcripts x non-reference levels: the case of its gene, or "Null".
#   size               total abundance of each group before the rescaling to TPM
#                      (the baseline sums to 1).
#   library.size            library size per sample.
#   params             the simParams used.
simTPM <- function(baseline, group,
                   de = list(DTE = list(prop = 0.05), DTU = list(prop = 0.025),
                             DTUswap = list(prop = 0.025), DTEDTU = list(prop = 0.05)),
                   params = simParams(), library.size = 5e7) {
  if (anyNA(group)) stop("group must not contain NA")
  group <- as.factor(group)
  if (nlevels(group) < 2L) stop("group must have at least two levels")
  n <- length(group)
  b <- .checkBaseline(baseline)
  if (!inherits(params, "simParams")) params <- do.call(simParams, as.list(params))
  if (!is.null(params$duplication.rate))
    stop("params$duplication.rate must be NULL: the PCR of reads is set in simFASTQ() or simBulk()")
  if (any(params$noisy > n)) stop("params$noisy must index samples 1..", n)
  if (!is.numeric(library.size) || any(!is.finite(library.size)) || any(library.size <= 0))
    stop("library.size must be positive and finite")
  if (length(library.size) == 1L) library.size <- rep(library.size, n)
  if (length(library.size) != n) stop("library.size must have one value or one per sample")

  rows <- .geneRows(b)
  design <- if (is.data.frame(de)) .checkDesign(de, b, group, rows) else makeDesign(b, group, de)
  app <- .applyDesign(b, group, design, rows)
  m <- app$m
  design <- app$design

  levs <- levels(group)
  lfc <- log2(m / b$Baseline)
  lfc[!is.finite(lfc)] <- 0                          # unexpressed transcripts
  dimnames(lfc) <- list(b$TranscriptID, levs)
  lfcVs <- log2(m[, -1L, drop = FALSE] / m[, 1L])
  lfcVs[!is.finite(lfcVs)] <- 0
  dimnames(lfcVs) <- list(b$TranscriptID, levs[-1L])
  size <- setNames(colSums(m), levs)
  gstat <- matrix("Null", nrow(b), length(levs) - 1L,
                  dimnames = list(b$TranscriptID, levs[-1L]))
  gi <- rows[match(design$GeneID, names(rows))]
  gstat[cbind(unlist(gi), rep(match(design$level, levs[-1L]), lengths(gi)))] <-
    rep(design$case, lengths(gi))

  mean <- .perMillion(m)
  M <- mean[, as.integer(group), drop = FALSE]
  phi <- .dispersion(M, b$EffectiveLength, library.size, group, b$GeneID, params)
  tpm <- .drawTPM(M, phi)

  reps <- ave(seq_along(group), group, FUN = seq_along)
  samples <- paste(group, paste0("rep", reps), sep = "_")
  dimnames(tpm) <- dimnames(phi) <- list(b$TranscriptID, samples)
  dimnames(mean) <- list(b$TranscriptID, levels(group))
  structure(list(tpm = tpm, mean = mean, phi = phi, group = group, baseline = b,
                 design = design, lfc = lfc, lfcVsFirst = lfcVs, deVsFirst = lfcVs != 0,
                 gene.status = gstat, size = size, library.size = library.size, params = params),
            class = "simTPM")
}

print.simTPM <- function(x, ...) {
  cat("simTPM: ", nrow(x$tpm), " transcripts x ", ncol(x$tpm), " samples\n", sep = "")
  cat("groups: ", paste0(levels(x$group), " (", tabulate(x$group), ")",
                         collapse = ", "), "\n", sep = "")
  ng <- length(unique(x$baseline$GeneID))
  for (lev in levels(x$group)[-1L]) {
    st <- table(x$design$case[x$design$level == lev])
    cat(lev, " vs ", levels(x$group)[1L], ": ",
        paste(c(paste(names(st), st, sep = " = "), paste("Null =", ng - sum(st))),
              collapse = ", "), " genes\n", sep = "")
  }
  invisible(x)
}

# simFASTQ: simulate paired-end reads from a simTPM object with simBulk(),
# one library per sample (multithreaded via `nthreads`) with the library sizes stored
# in x$library.size, and write the truth. The TPM of the simulated transcripts is placed in
# FASTA order (other FASTA transcripts get 0). Seven gzip TSV metadata files are written
# to `output.dir`: counts, tpm, lfc (x$lfcVsFirst), transcript.status (x$deVsFirst as
# 0 / 1) and gene.status (one column per non-reference level), design, and targets (one row per sample: FASTQ paths and
# simBulk's adapter.dimers / library.complexity). Any further
# per-transcript column simBulk returns (EffectiveLength, NOptical, NMolecules,
# NObserved) is written as <column>.tsv.gz, laid out like counts. With a background file
# (background = , from backgroundSequences()) the background reads per record and sample are
# written to background.tsv.gz (ID, source, Length, one column per sample). If the seven files
# already exist and every R1 / R2 file listed in targets exists, the function returns early.
# targets is written last, so its presence means the run finished.
#   x                   a simTPM object.
#   transcript.file     transcriptome FASTA (GENCODE-style headers) containing every
#                       simulated transcript.
#   output.dir          output directory for the FASTQ files (<sample>_R1.fastq.gz, ...) and
#                       the metadata TSVs; use a new one for every run.
#   quality.profile     quality profile: a built-in name ("novaseqx-150",
#                       "novaseqx-150-nextera", "novaseqx-100", "novaseq6000-100",
#                       "nextseq2000-66", "nextseq500-81") or a profile object from
#                       getQualityProfile() / estimateQualityProfile. It fixes
#                       the read length and adapter; fragment lengths use simBulk's
#                       defaults.
#   nthreads            threads for simBulk() (output does not depend on it).
#   ...                 further arguments passed to simBulk() (e.g.
#                       degradation.rate, gc.bias, duplication.rate,
#                       optical.duplication.rate, strandedness, background).
# Returns (invisibly) the named vector of output file paths.
simFASTQ <- function(x, transcript.file, output.dir,
                     quality.profile = "novaseqx-150", nthreads = 1, ...) {
  if (!inherits(x, "simTPM")) stop("x must be made by simTPM()")
  n <- ncol(x$tpm)
  sn <- colnames(x$tpm)
  if (any(!nzchar(sn) | grepl("[/\\]", sn) | sn %in% c(".", "..")))
    stop("sample names become file names: they must not be empty, contain '/' or '\\', or be '.' or '..'")

  dir.create(output.dir, showWarnings = FALSE, recursive = TRUE)
  output.dir <- normalizePath(output.dir)

  out.files <- .outputPaths(output.dir)
  done <- .finishedRun(x, out.files)
  if (!is.null(done)) {
    message("Reads already simulated!")
    return(invisible(done))
  }

  contigs <- .readFasta(transcript.file)
  k <- match(rownames(x$tpm), contigs$TranscriptID)
  if (anyNA(k))
    stop(sum(is.na(k)), " simulated transcript(s) are absent from the FASTA")
  info <- contigs[, c("TranscriptID", "Length", "GeneID")]
  rownames(info) <- NULL
  # simBulk matches expression levels to the FASTA by position, so every table is in
  # FASTA order; transcripts outside the simulation get `fill`.
  inFasta <- function(x, fill) {
    out <- matrix(fill, nrow(info), ncol(x), dimnames = list(NULL, colnames(x)))
    out[k, ] <- x
    out
  }
  tpm <- inFasta(x$tpm, 0)

  message("Simulating reads...")
  # simBulk simulates one library per call (multithreaded within the library).
  samples <- colnames(tpm)
  prefix <- file.path(output.dir, samples)
  transcript.file <- normalizePath(transcript.file)
  per.tx <- list()           # NReads and any further simBulk column, tx x samples
  bg <- NULL                 # background reads per record and sample (with simBulk's background =)
  targets <- data.frame(sample = samples, R1 = paste0(prefix, "_R1.fastq.gz"),
                        R2 = paste0(prefix, "_R2.fastq.gz"), stringsAsFactors = FALSE)
  for (i in seq_len(n)) {
    res <- simBulk(transcript.file = transcript.file,
                          expression.levels = tpm[, i],
                          output.prefix = prefix[i],
                          library.size = round(x$library.size[i]),
                          quality.profile = quality.profile,
                          simplify.transcript.names = TRUE,
                          nthreads = nthreads, ...)
    for (col in setdiff(names(res), c("TranscriptID", "Length"))) {
      if (is.null(per.tx[[col]]))
        per.tx[[col]] <- matrix(NA, nrow(info), n, dimnames = list(NULL, samples))
      per.tx[[col]][, i] <- res[[col]]
    }
    for (a in c("adapter.dimers", "library.complexity")) {
      if (!is.null(attr(res, a))) targets[i, a] <- attr(res, a)
    }
    b <- attr(res, "background")
    if (!is.null(b)) {
      if (is.null(bg)) bg <- b[c("ID", "source", "Length")]
      bg[[samples[i]]] <- b$NReads
    }
  }
  i1 <- paste0(prefix, "_I1.fastq.gz")   # UMI index reads (umi.location = "I1")
  if (all(file.exists(i1))) targets$I1 <- i1

  message("Saving metadata...")
  # Gene status per non-reference level: the design case, "Null" for the other
  # simulated genes, NA for genes outside the simulation.
  genes <- unique(info$GeneID)
  gene <- data.frame(GeneID = genes, stringsAsFactors = FALSE)
  for (lev in colnames(x$gene.status)) {
    st <- ifelse(genes %in% x$baseline$GeneID, "Null", NA)
    d <- x$design[x$design$level == lev, ]
    st[match(d$GeneID, genes)] <- d$case
    gene[[lev]] <- st
  }
  .writeTSV(cbind(info, per.tx$NReads), out.files["counts"])
  .writeTSV(cbind(info, tpm), out.files["tpm"])
  .writeTSV(cbind(info, inFasta(x$lfcVsFirst, NA)), out.files["lfc"])
  .writeTSV(data.frame(TranscriptID = info$TranscriptID,
                          inFasta(x$deVsFirst + 0L, NA), check.names = FALSE),
               out.files["transcript"])
  .writeTSV(gene, out.files["gene"])
  .writeTSV(x$design, out.files["design"])
  if (!is.null(bg)) {
    out.files["background"] <- file.path(output.dir, "background.tsv.gz")
    .writeTSV(bg, out.files["background"])
  }
  for (col in setdiff(names(per.tx), "NReads")) {
    f <- file.path(output.dir, paste0(tolower(col), ".tsv.gz"))
    .writeTSV(cbind(info, per.tx[[col]]), f)
    out.files[tolower(col)] <- f
  }
  .writeTSV(targets, out.files["targets"])   # last: its presence marks a finished run
  invisible(out.files)
}

# .finishedRun: the paths a finished simFASTQ() run of x in the folder of out.files returned (the
# seven metadata files, then the background and the extra per-transcript tables that exist), or
# NULL if the run is unfinished (a file missing) or was made from another simulation: other
# samples, library sizes (the column sums of counts) or TPM. Files are read as written (no quotes).
.finishedRun <- function(x, out.files) {
  if (!all(file.exists(out.files))) return(NULL)
  rd <- function(f) utils::read.delim(f, quote = "", comment.char = "", check.names = FALSE, stringsAsFactors = FALSE)
  tg <- utils::read.delim(out.files["targets"], quote = "", comment.char = "", colClasses = "character")
  sn <- colnames(x$tpm)
  if (!all(file.exists(c(tg$R1, tg$R2)))) return(NULL)
  same <- identical(tg$sample, sn)
  if (same) {
    cn <- rd(out.files["counts"])
    tp <- rd(out.files["tpm"])
    m <- match(rownames(x$tpm), tp$TranscriptID)
    same <- all(sn %in% names(cn)) && isTRUE(all.equal(unname(colSums(cn[sn])), round(as.numeric(x$library.size)))) &&
      !anyNA(m) && isTRUE(all.equal(unname(as.matrix(tp[m, sn])), unname(x$tpm), check.attributes = FALSE))
  }
  if (!same) {
    message("output.dir holds the reads of another simulation; simulating again.")
    return(NULL)
  }
  extra <- c("background", "effectivelength", "noptical", "nmolecules", "nobserved")
  ef <- file.path(dirname(out.files[1]), paste0(extra, ".tsv.gz"))
  names(ef) <- extra
  c(out.files, ef[file.exists(ef)])
}

# .outputPaths: the seven metadata files simFASTQ() writes to `output.dir` (here `dest`), named
# (the output contract; their presence means the run is finished).
.outputPaths <- function(dest) {
  files <- file.path(dest, c("counts.tsv.gz", "targets.tsv.gz", "tpm.tsv.gz",
                             "transcript.status.tsv.gz", "gene.status.tsv.gz",
                             "lfc.tsv.gz", "design.tsv.gz"))
  names(files) <- c("counts", "targets", "tpm", "transcript", "gene", "lfc", "design")
  files
}

# .writeTSV: write a data frame to a gzip-compressed, tab-separated file (base R).
.writeTSV <- function(x, file) {
  con <- gzfile(file, "w")
  on.exit(close(con))
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
  invisible(file)
}
