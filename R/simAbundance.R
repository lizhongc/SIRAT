# Log2 fold changes for a multi-group design: for each level after the first, round(prop * G) genes
# are chosen at random and given a log2 fold change relative to the first level, drawn by dist:
# "null" +lfc or -lfc with equal probability; "uniform" U(-lfc, lfc); "normal" N(0, sd = lfc).
# prop, lfc and dist are one value for every later level, or one value per later level (in level order).
# Returns a G x nlevels matrix; column 1 is zero.
makeLFC <- function(G, nlevels, prop = 0.1, lfc = 2, dist = c("null", "uniform", "normal")) {
  dists <- c("null", "uniform", "normal")
  if (identical(dist, dists)) dist <- "null"
  if (!is.character(dist) || anyNA(dist) || !all(dist %in% dists)) stop("dist must be \"null\", \"uniform\" or \"normal\"")
  if (!is.numeric(prop) || anyNA(prop) || any(prop < 0 | prop > 1)) stop("prop must be in [0, 1]")
  if (!is.numeric(lfc) || any(!is.finite(lfc)) || any(lfc <= 0)) stop("lfc must be positive numbers")
  nl <- max(nlevels - 1, 0)
  for (x in list(prop, lfc, dist)) {
    if (length(x) != 1 && length(x) != nl) stop("prop, lfc and dist must have one value, or one per level after the first (", nl, ")")
  }
  out <- matrix(0, G, nlevels)
  if (nlevels > 1) {
    prop <- rep_len(prop, nl)
    lfc <- rep_len(lfc, nl)
    dist <- rep_len(dist, nl)
    for (l in 2:nlevels) {
      i <- sample(G, round(prop[l - 1] * G))
      out[i, l] <- .drawLFC(length(i), lfc[l - 1], dist[l - 1])
    }
  }
  out
}

# n log2 fold changes of size lfc from dist ("null", "uniform" or "normal"; see makeLFC).
.drawLFC <- function(n, lfc, dist) {
  switch(dist,
    null = sample(c(-lfc, lfc), n, replace = TRUE),
    uniform = stats::runif(n, -lfc, lfc),
    normal = stats::rnorm(n, 0, lfc))
}

# G x nlevels(f) matrix of log2 effects from spec: a G x nlevels(f) matrix used as given, or list(prop, lfc, dist)
# passed to makeLFC(), whose values may be one per level after the first, named by level or in level order.
# name and what are used in messages (e.g. "de" and "group"). Used by simAbundance() and simPairCounts().
.effectMatrix <- function(G, f, spec, name, what) {
  L <- nlevels(f)
  if (is.matrix(spec)) {
    if (!identical(dim(spec), c(as.integer(G), L))) stop(name, " matrix must be ngenes x nlevels(", what, ")")
    return(spec)
  }
  for (field in intersect(names(spec), c("prop", "lfc", "dist"))) {
    x <- spec[[field]]
    if (length(x) > 1 && !is.null(names(x))) {
      if (!setequal(names(x), levels(f)[-1])) stop(name, "$", field, " names must be the ", what, " levels after the first: ", paste(levels(f)[-1], collapse = ", "))
      spec[[field]] <- unname(x[levels(f)[-1]])
    }
  }
  do.call(makeLFC, c(list(G = G, nlevels = L), spec))
}

# Abundance matrix for a group design with optional batch effects:
# log2 a_gi = log2 p_g + lfc_g,group(i) + blfc_g,batch(i), every column rescaled to sum to 1, with
# Good-Turing baseline p_g from .baselineProps(ngenes, baseline) (ngenes = NULL: the number of reference genes). de and be: list(prop, lfc, dist) passed to
# makeLFC() for the groups and the batches, or G x levels matrices of log2 effects (first level 0); in the
# lists, prop, lfc and dist may have one value per level after the first, named by level or in level order.
# effects: "centred" (default) centres each gene's effects on the midpoint of their range across levels (for
# two groups -beta/2 and +beta/2; for a gene DE in one of three groups -beta/2, +beta/2, -beta/2), so up- and
# down-regulated genes have the same average abundance; "reference" puts each effect
# on the non-reference levels (first level at baseline, as in the published voom design); contrasts between
# levels are the same.
# size: the normalizing totals S_i = sum_g p_g 2^(lfc + blfc), used by simCounts(composition = "fixnull").
# lfcVsFirst: G x (groups - 1) log2 fold changes of each later group against the first, as drawn (not
# affected by centring); deVsFirst = lfcVsFirst != 0, the truth for each comparison with the first group.
# Unused levels of group and batch are dropped.
# Returns a list of class "simAbundance".
simAbundance <- function(group, ngenes = NULL, baseline = NULL, de = list(prop = 0.1, lfc = 2, dist = "null"), batch = NULL, be = list(prop = 0.2, lfc = 1, dist = "normal"), effects = c("centred", "reference")) {
  effects <- match.arg(effects)
  if (anyNA(group)) stop("group must not contain NA")
  group <- droplevels(as.factor(group))
  n <- length(group)
  p <- .baselineProps(ngenes, baseline)
  G <- length(p)
  genes <- paste0("gene", seq_len(G))
  makeEffects <- function(f, spec, name, what) {
    m <- .effectMatrix(G, f, spec, name, what)
    vs <- m[, -1, drop = FALSE] - m[, 1]
    dimnames(vs) <- list(genes, levels(f)[-1])
    if (effects == "centred") m <- m - (apply(m, 1, max) + apply(m, 1, min)) / 2
    dimnames(m) <- list(genes, levels(f))
    list(m = m, vs = vs)
  }
  eff <- makeEffects(group, de, "de", "group")
  lfc <- eff$m
  lfcVsFirst <- eff$vs
  loga <- log2(p) + lfc[, as.integer(group), drop = FALSE]
  blfc <- NULL
  if (!is.null(batch)) {
    if (length(batch) != n || anyNA(batch)) stop("batch must have one level per sample, without NA")
    batch <- droplevels(as.factor(batch))
    blfc <- makeEffects(batch, be, "be", "batch")$m
    loga <- loga + blfc[, as.integer(batch), drop = FALSE]
  }
  a <- 2^loga
  size <- colSums(a)
  a <- t(t(a) / size)
  dimnames(a) <- list(genes, paste0("sample", seq_len(n)))
  structure(list(abundance = a, group = group, lfc = lfc, batch = batch, blfc = blfc, baseline = p,
    lfcVsFirst = lfcVsFirst, deVsFirst = lfcVsFirst != 0, size = unname(size)), class = "simAbundance")
}
