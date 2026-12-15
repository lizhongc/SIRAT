# Baseline abundance from salmon output (base R), in two stages:
#   1. gene abundance p_g, a share of reads, estimated by `dist` from the gene counts;
#   2. isoform fractions phi_t within each gene, then the per-molecule (TPM-scale)
#      baseline tau_t proportional to p_g * phi_t / EffectiveLength_t.

# .readQuant: read salmon quant.sf files. `dir` is one or more directories (each
# searched recursively, one quant.sf per sample subfolder) or quant.sf files. All
# files must share the same transcript set.
# Returns list(transcript = ids, name = full salmon Name of the first file (aligned to
# ids), reads, efflen = transcripts x samples matrices of NumReads and EffectiveLength).
.readQuant <- function(dir, ignore.after.bar = TRUE) {
  if (!is.character(dir) || !length(dir)) stop("'dir' must be directories or quant.sf files")
  files <- unlist(lapply(dir, function(d) {
    if (dir.exists(d)) return(list.files(d, pattern = "^quant\\.sf$", recursive = TRUE,
                                         full.names = TRUE))
    if (file.exists(d)) return(d)
    stop("'", d, "' does not exist")
  }))
  if (!length(files))
    stop("no 'quant.sf' files found under ", paste0("'", dir, "'", collapse = ", "))
  message("Found ", length(files), " quant.sf file(s)")

  cols <- c("Name", "EffectiveLength", "NumReads")
  read_one <- function(f) {
    q <- read.delim(f, stringsAsFactors = FALSE)
    if (!all(cols %in% names(q)))
      stop("'", f, "' is not a salmon quant.sf (needs ", paste(cols, collapse = ", "), ")")
    id <- if (isTRUE(ignore.after.bar)) sub("\\|.*$", "", q$Name) else q$Name
    if (anyDuplicated(id))
      stop("duplicated transcript IDs in '", f, "'")
    if (!(sum(q$NumReads) > 0))
      stop("'", f, "' has no reads (all NumReads zero)")
    list(id = id, name = q$Name, reads = q$NumReads, efflen = q$EffectiveLength)
  }

  parts <- lapply(files, read_one)
  ids <- parts[[1L]]$id
  pick <- function(what) {
    m <- vapply(parts, function(p) {
      if (!setequal(p$id, ids))
        stop("quant.sf files do not share the same transcript set")
      p[[what]][match(ids, p$id)]
    }, numeric(length(ids)))
    matrix(m, length(ids), dimnames = list(ids, NULL))
  }
  list(transcript = ids, name = parts[[1L]]$name, reads = pick("reads"),
       efflen = pick("efflen"))
}

# .builtin: the built-in salmon quantifications, one per assembly + GENCODE release,
# newest release last within an assembly. The files are in data-raw/baselines of the
# SIRAT repository (.baselineURL) and are downloaded on first use; md5 is checked after
# the download.
.builtin <- data.frame(
  assembly = c("hg38", "hg38", "hg38", "mm39", "mm39"),
  release = c("48", "49", "50", "M38", "M39"),
  file = c("GSE172421-H1975-gencode48.rds", "GSE172421-H1975-gencode49.rds",
           "GSE172421-H1975-gencode50.rds", "GSE227748-Basal-gencodeM38.rds",
           "GSE227748-Basal-gencodeM39.rds"),
  md5 = c("0d68d66d7fd8facf2dcf66a6ee231fef", "f0d6e6dbb5b178ed8136344a953109ad",
          "7fe61d31553228a78bff178de60475c9", "847e69a54b78ba28a930b0de1356c6e8",
          "8315e4bbd3109424f57b2505af90fe94"),
  stringsAsFactors = FALSE)

# Where the built-in quantifications are downloaded from: data-raw/baselines on the main
# branch of the repository. A file there is never changed or deleted, since installed
# versions download it by name; a new or corrected one gets a new file name and row in
# .builtin. The option SIRAT.baselineURL replaces the URL (used to test the download
# from a local folder).
.baselineURL <- "https://raw.githubusercontent.com/lizhongc/SIRAT/main/data-raw/baselines"

# .cachedBaseline: path of built-in quantification `file` (with md5 `md5`) in `cache`,
# downloaded from .baselineURL on first use. A download with the wrong md5 is deleted
# and is an error.
.cachedBaseline <- function(file, md5, cache) {
  path <- file.path(cache, file)
  if (file.exists(path) && unname(tools::md5sum(path)) == md5) return(path)
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  url <- paste0(getOption("SIRAT.baselineURL", .baselineURL), "/", file)
  message("Downloading ", url, " ...")
  utils::download.file(url, path, mode = "wb", quiet = TRUE)
  if (unname(tools::md5sum(path)) != md5) {
    unlink(path)
    stop("the download of ", url, " is damaged (md5 mismatch); try again")
  }
  path
}

# .builtinQuant: a built-in salmon quantification, in the form of .readQuant() plus its
# genes and biotypes (gene, type) and its GENCODE release (release; NULL picks the
# newest for the assembly). hg38: GEO GSE172421, H1975 cell line; mm39: GEO GSE227748,
# Basal mammary epithelial cells; 3 libraries each, transcripts with reads only.
.builtinQuant <- function(assembly, release, cache) {
  b <- .builtin[.builtin$assembly == assembly, , drop = FALSE]
  if (is.null(release)) release <- b$release[nrow(b)]
  release <- as.character(release)
  if (!release %in% b$release)
    stop("no built-in quantification for ", assembly, " release \"", release,
         "\"; available: ", paste(b$release, collapse = ", "), " (or give 'dir')")
  k <- b$release == release
  x <- readRDS(.cachedBaseline(b$file[k], b$md5[k], cache))
  message("Using the built-in salmon quantification: ", x$source)
  n <- length(x$TranscriptID)
  list(transcript = x$TranscriptID, name = x$TranscriptID, gene = x$GeneID,
       type = x$TranscriptType, release = release,
       reads = matrix(x$NumReads, n, dimnames = list(x$TranscriptID, NULL)),
       efflen = matrix(x$EffectiveLength, n, ncol(x$NumReads),
                       dimnames = list(x$TranscriptID, NULL)))
}

# .annotateTx: gene and set membership of the salmon transcripts.
# GeneID comes from (1) the salmon Name (GENCODE field 2; q$gene when given), (2) the FASTA headers,
# (3) a tx2gene data frame (columns transcript, gene) or (4) the GENCODE GTF of
# `assembly` + `release`. The FASTA and the GTF are read only when the salmon names
# lack what is needed (the GTF may have to be downloaded). Salmon transcripts missing
# from the GTF (another release, spike-ins) give a warning: their gene is the
# transcript itself, they are not protein-coding, not canonical and not MANE. If none
# of them is in the GTF, it is an error. Set membership: "all" keeps every transcript; "protein_coding"
# needs transcript biotypes (salmon Name field 8, FASTA or GTF); "canonical" and "MANE"
# need the GTF tags Ensembl_canonical and MANE_Select.
# Returns data.frame(GeneID, keep), aligned to q$transcript.
.annotateTx <- function(q, set, fasta, tx2gene, assembly, release, cache) {
  needGTF <- set %in% c("canonical", "MANE")
  if (needGTF && is.null(release))
    stop("set = \"", set, "\" needs 'assembly' and 'release' (GENCODE GTF tags)")
  gtf <- NULL                # GENCODE table aligned to the salmon transcripts
  getGTF <- function() {
    if (is.null(gtf) && !is.null(release)) {
      tbl <- .gencodeTable(assembly, release, cache)
      gtf <<- tbl[match(q$transcript, tbl$TranscriptID), , drop = FALSE]
      miss <- is.na(gtf$TranscriptID)
      src <- paste("GENCODE", assembly, "release", release)
      if (all(miss))
        stop("none of the ", length(miss), " salmon transcripts are in ", src,
             ": check that 'assembly' and 'release' match the salmon index")
      if (any(miss))
        warning(sum(miss), " of ", length(miss), " salmon transcripts are not in ", src,
                " (e.g. ", paste(head(q$transcript[miss], 3), collapse = ", "),
                "); check that 'release' matches the salmon index", call. = FALSE)
    }
    gtf
  }
  contigs <- NULL
  fromFasta <- function(col) {
    if (is.null(contigs))
      contigs <<- .readFasta(fasta)[, c("TranscriptID", "GeneID", "TranscriptType")]
    idx <- match(q$transcript, contigs$TranscriptID)
    if (anyNA(idx))
      stop(sum(is.na(idx)), " salmon transcript(s) are absent from the FASTA")
    contigs[[col]][idx]
  }

  gene <- if (is.null(q$gene)) .headerField(q$name, 2) else q$gene
  if (anyNA(gene)) {
    if (!is.null(fasta)) {
      gene <- fromFasta("GeneID")
    } else if (!is.null(tx2gene)) {
      tx2gene <- as.data.frame(tx2gene, stringsAsFactors = FALSE)
      idx <- match(q$transcript, tx2gene[[1L]])
      if (anyNA(idx))
        stop(sum(is.na(idx)), " salmon transcript(s) are absent from 'tx2gene'")
      gene <- tx2gene[[2L]][idx]
    } else if (!is.null(getGTF())) {
      gene <- getGTF()$GeneID
      gene[is.na(gene)] <- q$transcript[is.na(gene)]   # not in the GTF: its own gene
    } else {
      stop("cannot map transcripts to genes: the salmon 'Name' has no gene field; ",
           "provide 'fasta', 'tx2gene' or 'assembly' and 'release'")
    }
  }

  keep <- switch(set,
    all = rep(TRUE, length(gene)),
    protein_coding = {
      type <- if (is.null(q$type)) .headerField(q$name, 8) else q$type
      if (anyNA(type) && !is.null(fasta)) type <- fromFasta("TranscriptType")
      if (anyNA(type) && !is.null(getGTF())) type <- getGTF()$TranscriptType
      else if (anyNA(type))
        stop("set = \"protein_coding\" needs transcript biotypes: GENCODE salmon names, ",
             "'fasta', or 'assembly' and 'release'")
      !is.na(type) & type == "protein_coding"       # NA: not in the GTF
    },
    canonical = !is.na(getGTF()$canonical) & getGTF()$canonical,
    MANE = !is.na(getGTF()$MANE) & getGTF()$MANE)
  if (needGTF) {
    lost <- setdiff(gene[is.na(getGTF()$TranscriptID)], gene[keep])
    if (length(lost))
      warning(length(lost), " gene(s) have no '", set, "' transcript among the salmon ",
              "transcripts found in the GTF and are left out", call. = FALSE)
  }
  data.frame(GeneID = gene, keep = keep, stringsAsFactors = FALSE)
}

# .geneShares: stage 1. Gene read shares (summing to one) of the expressed genes from
# their rounded counts K (genes x libraries) by `dist`:
#   observed  k / N of each library, averaged over libraries;
#   GT        Simple Good-Turing proportions of each library, averaged;
#   EB        empirical Bayes: lambda drawn from its posterior under the LN2 fit of each
#             library, as proportions, averaged;
#   LN2, Zipf the model is fitted to each library, the fits are averaged on the
#             log-proportion scale, and one draw per gene is assigned at random.
.geneShares <- function(K, dist) {
  colShare <- function(m) t(t(m) / colSums(m))
  switch(dist,
    observed = rowMeans(colShare(K)),
    GT = rowMeans(colShare(.goodTuringProportions(K))),
    EB = rowMeans(apply(K, 2L, function(x) {
      lam <- .abPost(.abFit("LN2", x), x)
      lam / sum(lam)
    })),
    {
      fits <- lapply(seq_len(ncol(K)), function(i) .abShift(.abFit(dist, K[, i])))
      fit <- fits[[1L]]
      fit$par <- rowMeans(vapply(fits, function(f) f$par, numeric(length(fit$par))))
      y <- .abDraw(fit, nrow(K))
      p <- exp(y - max(y))
      p / sum(p)
    })
}

# makeBaseline: per-transcript baseline (TPM scale) for simTPM() from salmon
# quant.sf files.
#   dir    one or more directories (searched recursively, one quant.sf per library) or
#          quant.sf files; NULL (the default) uses the built-in quantification of
#          `assembly` + `release` (see .builtin, .builtinQuant).
#   dist   stage 1, the gene abundance: "EB" (empirical Bayes, the default),
#          "observed" (salmon counts as they are), "GT" (Simple Good-Turing), "LN2" or "Zipf"
#          (draws from the fitted distribution, assigned to genes at random). Fitted on
#          the expressed genes (at least one read in any library); genes never seen
#          get a baseline of zero.
#   set    transcripts kept: "all" (all annotated, i.e. all salmon transcripts),
#          "protein_coding" (transcript biotype), "canonical" (Ensembl_canonical) or
#          "MANE" (MANE_Select; human only). Each gene keeps its stage-1 share; its
#          reads are shared among its kept transcripts in proportion to their reads,
#          or equally if they have none.
#   assembly, release  the built-in quantification when dir is NULL (release NULL: the
#          newest built-in for the assembly), and the GENCODE GTF for the
#          "canonical"/"MANE" sets (and a fallback for genes and biotypes); assembly is
#          an assembly key ("hg38"/"mm39"). With dir, no GTF unless release is given.
#   cache  where the GTF and the built-in quantifications are downloaded.
#   fasta, tx2gene  fallbacks for genes and biotypes when the salmon Name lacks them.
#   ignore.after.bar  keep only the transcript ID before the first '|' of the Name.
# Returns data.frame(TranscriptID, GeneID, Baseline, EffectiveLength) for the kept
# transcripts: Baseline sums to one; EffectiveLength is the mean over libraries.
makeBaseline <- function(dir = NULL, dist = c("EB", "observed", "GT", "LN2", "Zipf"),
                         set = c("all", "protein_coding", "canonical", "MANE"),
                         assembly = c("hg38", "mm39"), release = NULL, fasta = NULL,
                         tx2gene = NULL, ignore.after.bar = TRUE,
                         cache = tools::R_user_dir("SIRAT", "cache")) {
  dist <- match.arg(dist)
  set <- match.arg(set)
  assembly <- match.arg(assembly)
  if (is.null(dir)) {
    q <- .builtinQuant(assembly, release, cache)
    release <- q$release
  } else {
    q <- .readQuant(dir, ignore.after.bar)
  }
  ann <- .annotateTx(q, set, fasta, tx2gene, assembly, release, cache)
  if (!any(ann$keep))
    stop("no transcripts in set '", set, "'")

  # Stage 1: gene read shares; never-seen genes stay at zero.
  K <- round(rowsum(q$reads, ann$GeneID))
  seen <- rowSums(K) > 0
  if (sum(seen) < 2)
    stop("at least 2 genes with reads are needed to estimate a baseline; the quantification has ", sum(seen))
  pg <- setNames(numeric(nrow(K)), rownames(K))
  pg[seen] <- .geneShares(K[seen, , drop = FALSE], dist)

  # Stage 2: isoform fractions of the kept transcripts (libraries pooled), then
  # divide by the effective length for a per-molecule baseline. A transcript with
  # effective length 0 (shorter than any fragment) gets baseline 0.
  gene <- ann$GeneID[ann$keep]
  r <- rowSums(q$reads)[ann$keep]
  tot <- tapply(r, gene, sum)[gene]
  ntx <- tabulate(match(gene, unique(gene)))[match(gene, unique(gene))]
  phi <- ifelse(tot > 0, r / tot, 1 / ntx)
  el <- rowMeans(q$efflen)[ann$keep]
  tau <- ifelse(el > 0, pg[gene] * phi / el, 0)
  data.frame(TranscriptID = q$transcript[ann$keep], GeneID = gene,
             Baseline = unname(tau / sum(tau)), EffectiveLength = unname(el),
             stringsAsFactors = FALSE)
}
