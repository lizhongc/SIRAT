# DE cases: the case registry, the design (which gene changes how, in which group) and
# the per-gene effects.
#
# Group 1 is the reference. Each other group gets its own design, drawn independently,
# as makeLFC() (simAbundance.R) does: a gene can be DTE in one group and Null in another. A case
# is a rule on one gene's baseline vector B (its transcripts, in baseline order):
#   eligible(B)        TRUE if the gene can take the case.
#   isoform(B)         indices of the isoforms the case acts on (NULL: the whole gene).
#   effect(B, lfc, a)  the gene's abundances in the changed group (a: those indices).
#   size(B, a)         the log2 effect implied by the isoforms, for a case whose size is
#                      not drawn (NULL: lfc is drawn from the spec).
#   centre             TRUE for an expression case: effect(B, lfc, a) / B is a factor per
#                      transcript, and each transcript's log2 effects across the levels are
#                      centred on the midpoint of their range (a gene changed in one level
#                      only: -l/2 in the other levels, +l/2 in it), so the group totals stay
#                      close to each other. FALSE (a usage case): the effect acts on the
#                      gene's reference-group abundances.
# Built-in cases (registered at load; see .onLoad), with l = lfc:
#   DTE      every isoform x 2^l                                    (usage kept; centred)
#   DTU      odds of the usage of isoform a x 2^l, others rescaled  (gene total kept)
#   DTUswap  the two most abundant isoforms a, b swap their abundance (gene total kept);
#            l = log2(B_b / B_a), the change of a
#   DTEDTU   isoform a x 2^l                                        (both change; centred)
# In a design, the isoforms of a case are its TranscriptIDs joined by ";".
# Register more with registerCase().

.cases <- new.env(parent = emptyenv())

# registerCase: add (or replace) a DE case in the registry.
registerCase <- function(name, eligible, effect, isoform = NULL, size = NULL, centre = FALSE) {
  stopifnot(is.character(name), length(name) == 1L, name != "Null",
            is.function(eligible), is.function(effect),
            is.null(isoform) || is.function(isoform), is.null(size) || is.function(size),
            isTRUE(centre) || isFALSE(centre))
  assign(name, list(eligible = eligible, effect = effect, isoform = isoform, size = size,
                    centre = centre),
         envir = .cases)
  invisible(name)
}

# caseNames: names of the currently-registered DE cases.
caseNames <- function() ls(.cases)

.getCase <- function(name) {
  if (!exists(name, envir = .cases, inherits = FALSE))
    stop("unknown DE case: ", name)
  get(name, envir = .cases, inherits = FALSE)
}

# .registerBuiltins: (re)register the four built-in cases. Called from
# .onLoad so they are always present after the namespace loads.
.registerBuiltins <- function() {
  twoExpressed <- function(B) sum(B > 0) >= 2
  pickExpressed <- function(B) {
    i <- which(B > 0)
    i[sample.int(length(i), 1L)]
  }

  registerCase("DTE",
    eligible = function(B) sum(B) > 0,
    effect = function(B, lfc, a) B * 2^lfc,
    centre = TRUE)

  registerCase("DTU",
    eligible = twoExpressed,
    isoform = pickExpressed,
    effect = function(B, lfc, a) {
      u <- B / sum(B)
      ua <- u[a] * 2^lfc / (1 - u[a] + u[a] * 2^lfc)   # odds of usage x 2^lfc
      v <- u * (1 - ua) / (1 - u[a])                     # the others share the rest
      v[a] <- ua
      sum(B) * v
    })

  registerCase("DTUswap",
    eligible = function(B) {
      top <- sort(B[B > 0], decreasing = TRUE)
      length(top) >= 2 && top[1] > top[2]
    },
    isoform = function(B) order(B, decreasing = TRUE)[1:2],
    size = function(B, a) {
      if (length(a) != 2L) stop("'DTUswap' needs two isoforms")
      log2(B[a[2]] / B[a[1]])
    },
    effect = function(B, lfc, a) {
      B[a] <- B[rev(a)]
      B
    })

  registerCase("DTEDTU",
    eligible = twoExpressed,
    isoform = pickExpressed,
    effect = function(B, lfc, a) {
      B[a] <- B[a] * 2^lfc
      B
    },
    centre = TRUE)
  invisible(NULL)
}

# .checkSpec: complete and validate the per-case specification
# list(case = list(prop, lfc = 1, dist = "null"), ...); list() means no DE.
.checkSpec <- function(de) {
  if (is.list(de) && !length(de)) return(list())
  if (!is.list(de) || is.null(names(de)) || any(!nzchar(names(de))) || anyDuplicated(names(de)))
    stop("de must be a named list of cases, e.g. list(DTE = list(prop = 0.05, lfc = 1))")
  for (cs in names(de)) {
    .getCase(cs)
    sp <- modifyList(list(prop = NULL, lfc = 1, dist = "null"), as.list(de[[cs]]))
    if (!is.numeric(sp$prop) || length(sp$prop) != 1L || !is.finite(sp$prop) ||
        sp$prop < 0 || sp$prop > 1)
      stop("de$", cs, "$prop must be a single number in [0, 1]")
    if (!is.numeric(sp$lfc) || length(sp$lfc) != 1L || !is.finite(sp$lfc) || sp$lfc <= 0)
      stop("de$", cs, "$lfc must be a single positive number")
    if (!is.character(sp$dist) || length(sp$dist) != 1L || !sp$dist %in% c("null", "uniform", "normal"))
      stop("de$", cs, "$dist must be one of \"null\", \"uniform\" or \"normal\"")
    de[[cs]] <- sp
  }
  de
}

# .geneRows: transcript rows of each gene of a baseline, named by gene, in order of
# first appearance.
.geneRows <- function(b) {
  genes <- unique(b$GeneID)
  split(seq_len(nrow(b)), factor(b$GeneID, levels = genes))
}

.emptyDesign <- function()
  data.frame(GeneID = character(0), level = character(0), case = character(0),
             lfc = numeric(0), isoform = character(0), stringsAsFactors = FALSE)

# makeDesign: draw the DE design of a baseline for a group factor. For each non-reference
# level, independently, and each case in the order of names(de): round(prop * E) genes,
# with E the number of genes eligible for the case, are drawn from the eligible genes not
# yet used in that level; each gets the isoforms of its case (isoform cases) and a log2
# effect drawn from `dist` (see .drawLFC in simAbundance.R), or implied by those isoforms for a case with a
# size() rule (DTUswap).
# Returns a data frame with one row per DE gene and level: GeneID, level, case, lfc,
# isoform (TranscriptIDs joined by ";", NA for whole-gene cases).
makeDesign <- function(baseline, group,
                       de = list(DTE = list(prop = 0.05), DTU = list(prop = 0.025),
                                 DTUswap = list(prop = 0.025),
                                 DTEDTU = list(prop = 0.05))) {
  b <- .checkBaseline(baseline)
  if (anyNA(group)) stop("group must not contain NA")
  group <- as.factor(group)
  de <- .checkSpec(de)
  rows <- .geneRows(b)
  genes <- names(rows)
  elig <- lapply(names(de), function(cs) {
    ok <- .getCase(cs)$eligible
    vapply(rows, function(i) isTRUE(ok(b$Baseline[i])), logical(1))
  })
  names(elig) <- names(de)

  out <- list(.emptyDesign())
  for (lev in levels(group)[-1L]) {
    free <- rep(TRUE, length(genes))
    for (cs in names(de)) {
      sp <- de[[cs]]
      n <- round(sp$prop * sum(elig[[cs]]))
      cand <- which(elig[[cs]] & free)
      if (n > length(cand))
        stop("level '", lev, "': ", n, " '", cs, "' genes are needed but only ",
             length(cand), " eligible genes are left")
      if (n == 0) next
      pick <- cand[sample.int(length(cand), n)]
      free[pick] <- FALSE
      cs.fun <- .getCase(cs)
      iso <- rep(NA_character_, n)
      if (!is.null(cs.fun$isoform)) {
        a <- lapply(pick, function(g) cs.fun$isoform(b$Baseline[rows[[g]]]))
        iso <- vapply(seq_len(n), function(j)
          paste(b$TranscriptID[rows[[pick[j]]]][a[[j]]], collapse = ";"), character(1))
      }
      lfc <- if (is.null(cs.fun$size)) .drawLFC(n, sp$lfc, sp$dist) else
        vapply(seq_len(n), function(j) cs.fun$size(b$Baseline[rows[[pick[j]]]], a[[j]]),
               numeric(1))
      out[[length(out) + 1L]] <- data.frame(GeneID = genes[pick], level = lev, case = cs,
                                            lfc = lfc, isoform = iso, stringsAsFactors = FALSE)
    }
  }
  d <- do.call(rbind, out)
  rownames(d) <- NULL
  d
}

# .checkDesign: validate a design table against a baseline and a group factor.
.checkDesign <- function(d, b, group, rows) {
  d <- as.data.frame(d, stringsAsFactors = FALSE)
  need <- c("GeneID", "level", "case", "lfc")
  if (!all(need %in% names(d)))
    stop("a design must have columns ", paste(need, collapse = ", "), " (and isoform)")
  if (is.null(d$isoform)) d$isoform <- rep(NA_character_, nrow(d))
  d <- d[, c(need, "isoform")]
  d$level <- as.character(d$level)
  if (any(!d$level %in% levels(group)[-1L]))
    stop("design levels must be non-reference levels of group: ",
         paste(levels(group)[-1L], collapse = ", "))
  if (any(!d$GeneID %in% names(rows))) stop("design genes must be genes of the baseline")
  if (anyDuplicated(d[, c("GeneID", "level")]))
    stop("a gene can have at most one design row per level")
  d$lfc <- suppressWarnings(as.numeric(d$lfc))
  gi <- rows[match(d$GeneID, names(rows))]       # transcript rows of each design gene
  cases <- lapply(setNames(nm = unique(d$case)), .getCase)
  for (r in seq_len(nrow(d))) {
    cs <- cases[[d$case[r]]]
    i <- gi[[r]]
    if (!isTRUE(cs$eligible(b$Baseline[i])))
      stop("gene ", d$GeneID[r], " is not eligible for '", d$case[r], "'")
    if (!is.null(cs$isoform)) {
      a <- match(strsplit(d$isoform[r], ";", fixed = TRUE)[[1]], b$TranscriptID[i])
      if (!length(a) || anyNA(a) || any(b$Baseline[i][a] <= 0))
        stop("'", d$case[r], "' of gene ", d$GeneID[r],
             " needs expressed isoforms of the gene")
      if (!is.null(cs$size)) d$lfc[r] <- cs$size(b$Baseline[i], a)   # implied, not given
    }
  }
  if (any(!is.finite(d$lfc))) stop("design lfc must be finite numbers")
  rownames(d) <- NULL
  d
}

# .applyDesign: per-group abundances (transcripts x levels) from the baseline and a design.
# The centred cases (DTE, DTEDTU) act on the baseline, and each transcript's log2 effects
# are then centred on the midpoint of their range across the levels. The other cases (DTU, DTUswap) act on the gene's
# reference-group abundances: a gene with such a case in a level has no centred effect
# there, so that level and the reference agree before it, and the designed change against
# the reference is kept (a size() rule is evaluated there too).
# Returns list(m, design), the design with the lfc of any size() rule updated.
.applyDesign <- function(b, group, d, rows) {
  m <- matrix(b$Baseline, nrow(b), nlevels(group))
  gi <- rows[match(d$GeneID, names(rows))]       # transcript rows of each design gene
  lev <- match(d$level, levels(group))
  cases <- lapply(setNames(nm = unique(d$case)), .getCase)
  iso <- lapply(seq_len(nrow(d)), function(r)
    if (is.na(d$isoform[r])) NA_integer_ else
      match(strsplit(d$isoform[r], ";", fixed = TRUE)[[1]], b$TranscriptID[gi[[r]]]))
  centre <- vapply(d$case, function(cs) isTRUE(cases[[cs]]$centre), logical(1))
  for (r in which(centre)) {
    i <- gi[[r]]
    m[i, lev[r]] <- cases[[d$case[r]]]$effect(b$Baseline[i], d$lfc[r], iso[[r]])
  }
  x <- b$Baseline > 0
  E <- log2(m[x, , drop = FALSE] / b$Baseline[x])
  cols <- asplit(E, 2L)
  m[x, ] <- b$Baseline[x] * 2^(E - c(do.call(pmax, cols) + do.call(pmin, cols)) / 2)
  for (r in which(!centre)) {
    i <- gi[[r]]
    cs <- cases[[d$case[r]]]
    if (!is.null(cs$size)) d$lfc[r] <- cs$size(m[i, 1L], iso[[r]])
    m[i, lev[r]] <- cs$effect(m[i, 1L], d$lfc[r], iso[[r]])
  }
  list(m = m, design = d)
}
