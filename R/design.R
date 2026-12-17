.cases <- new.env(parent = emptyenv())

registerCase <- function(name, eligible, effect, isoform = NULL, size = NULL, centre = FALSE) {
	stopifnot(is.character(name), length(name) == 1L, name != "Null", is.function(eligible), is.function(effect), is.null(isoform) || is.function(isoform), is.null(size) || is.function(size), isTRUE(centre) || isFALSE(centre))
	assign(name, list(eligible = eligible, effect = effect, isoform = isoform, size = size, centre = centre), envir = .cases)
	invisible(name)
}

caseNames <- function() ls(.cases)

.getCase <- function(name) {
	if (!exists(name, envir = .cases, inherits = FALSE))
		stop("unknown DE case: ", name)
	get(name, envir = .cases, inherits = FALSE)
}

.registerBuiltins <- function() {
	twoExpressed <- function(B) sum(B > 0) >= 2
	pickExpressed <- function(B) {
		i <- which(B > 0)
		i[sample.int(length(i), 1L)]
	}

	registerCase("DTE", eligible = function(B) sum(B) > 0, effect = function(B, lfc, a) B * 2^lfc, centre = TRUE)

	registerCase("DTU", eligible = twoExpressed, isoform = pickExpressed, effect = function(B, lfc, a) {
			if (length(a) != 1L) stop("'DTU' needs one isoform")
			u <- B / sum(B)
			ua <- u[a] * 2^lfc / (1 - u[a] + u[a] * 2^lfc)
			v <- u * (1 - ua) / (1 - u[a])
			v[a] <- ua
			sum(B) * v
		})

	registerCase("DTUswap", eligible = function(B) {
			top <- sort(B[B > 0], decreasing = TRUE)
			length(top) >= 2 && top[1] > top[2]
		}, isoform = function(B) order(B, decreasing = TRUE)[1:2], size = function(B, a) {
			if (length(a) != 2L) stop("'DTUswap' needs two isoforms")
			log2(B[a[2]] / B[a[1]])
		}, effect = function(B, lfc, a) {
			B[a] <- B[rev(a)]
			B
		})

	registerCase("DTEDTU", eligible = twoExpressed, isoform = pickExpressed, effect = function(B, lfc, a) {
			if (length(a) != 1L) stop("'DTEDTU' needs one isoform")
			B[a] <- B[a] * 2^lfc
			B
		}, centre = TRUE)
	invisible(NULL)
}

.checkSpec <- function(de) {
	if (is.list(de) && !length(de)) return(list())
	if (!is.list(de) || is.null(names(de)) || any(!nzchar(names(de))) || anyDuplicated(names(de)))
		stop("de must be a named list of cases, e.g. list(DTE = list(prop = 0.05, lfc = 1))")
	for (cs in names(de)) {
		.getCase(cs)
		sp <- modifyList(list(prop = NULL, lfc = 1, dist = "null"), as.list(de[[cs]]))
		if (!is.numeric(sp$prop) || length(sp$prop) != 1L || !is.finite(sp$prop) || sp$prop < 0 || sp$prop > 1)
			stop("de$", cs, "$prop must be a single number in [0, 1]")
		if (!is.numeric(sp$lfc) || length(sp$lfc) != 1L || !is.finite(sp$lfc) || sp$lfc <= 0)
			stop("de$", cs, "$lfc must be a single positive number")
		if (!is.character(sp$dist) || length(sp$dist) != 1L || !sp$dist %in% c("null", "uniform", "normal"))
			stop("de$", cs, "$dist must be one of \"null\", \"uniform\" or \"normal\"")
		de[[cs]] <- sp
	}
	de
}

.geneRows <- function(b) {
	genes <- unique(b$GeneID)
	split(seq_len(nrow(b)), factor(b$GeneID, levels = genes))
}

.emptyDesign <- function()
	data.frame(GeneID = character(0), level = character(0), case = character(0), lfc = numeric(0), isoform = character(0), stringsAsFactors = FALSE)

makeDesign <- function(baseline, group, de = list(DTE = list(prop = 0.05), DTU = list(prop = 0.025), DTUswap = list(prop = 0.025), DTEDTU = list(prop = 0.05))) {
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
				stop("level '", lev, "': ", n, " '", cs, "' genes are needed but only ", length(cand), " eligible genes are left")
			if (n == 0) next
			pick <- cand[sample.int(length(cand), n)]
			free[pick] <- FALSE
			cs.fun <- .getCase(cs)
			iso <- rep(NA_character_, n)
			if (!is.null(cs.fun$isoform)) {
				a <- lapply(pick, function(g) cs.fun$isoform(b$Baseline[rows[[g]]]))
				iso <- vapply(seq_len(n), function(j) paste(b$TranscriptID[rows[[pick[j]]]][a[[j]]], collapse = ";"), character(1))
			}
			lfc <- if (is.null(cs.fun$size)) .drawLFC(n, sp$lfc, sp$dist) else
				vapply(seq_len(n), function(j) cs.fun$size(b$Baseline[rows[[pick[j]]]], a[[j]]), numeric(1))
			out[[length(out) + 1L]] <- data.frame(GeneID = genes[pick], level = lev, case = cs, lfc = lfc, isoform = iso, stringsAsFactors = FALSE)
		}
	}
	d <- do.call(rbind, out)
	rownames(d) <- NULL
	.redrawNull(b, group, d, rows, elig)
}

.redrawNull <- function(b, group, d, rows, elig) {
	genes <- names(rows)
	ref <- NULL
	for (r in seq_len(nrow(d))) {
		cs <- .getCase(d$case[r])
		if (isTRUE(cs$centre)) next
		if (is.null(ref)) ref <- .centredLevels(b, group, d, rows)[, 1L]
		tried <- character(0)
		repeat {
			i <- rows[[d$GeneID[r]]]
			a <- .isoIndex(b, i, d$isoform[r])
			lfc <- if (is.null(cs$size)) d$lfc[r] else cs$size(ref[i], a)
			if (!all(cs$effect(ref[i], lfc, a) == ref[i])) break
			tried <- c(tried, d$GeneID[r])
			cand <- which(elig[[d$case[r]]] & !genes %in% c(d$GeneID[d$level == d$level[r]], tried))
			if (!length(cand))
				stop("level '", d$level[r], "': no eligible gene is left for '", d$case[r], "' that changes against the reference level after the centring of the expression effects")
			g <- cand[sample.int(length(cand), 1L)]
			d$GeneID[r] <- genes[g]
			if (!is.null(cs$isoform)) {
				a <- cs$isoform(b$Baseline[rows[[g]]])
				d$isoform[r] <- paste(b$TranscriptID[rows[[g]]][a], collapse = ";")
			}
			if (!is.null(cs$size)) d$lfc[r] <- cs$size(b$Baseline[rows[[g]]], a)
		}
	}
	d
}

.checkDesign <- function(d, b, group, rows) {
	d <- as.data.frame(d, stringsAsFactors = FALSE)
	need <- c("GeneID", "level", "case", "lfc")
	if (!all(need %in% names(d)))
		stop("a design must have columns ", paste(need, collapse = ", "), " (and isoform)")
	if (is.null(d$isoform)) d$isoform <- rep(NA_character_, nrow(d))
	d <- d[, c(need, "isoform")]
	for (v in c("GeneID", "level", "case", "isoform")) d[[v]] <- as.character(d[[v]])
	if (any(!d$level %in% levels(group)[-1L]))
		stop("design levels must be non-reference levels of group: ", paste(levels(group)[-1L], collapse = ", "))
	if (any(!d$GeneID %in% names(rows))) stop("design genes must be genes of the baseline")
	if (anyDuplicated(d[, c("GeneID", "level")]))
		stop("a gene can have at most one design row per level")
	d$lfc <- suppressWarnings(as.numeric(if (is.factor(d$lfc)) as.character(d$lfc) else d$lfc))
	gi <- rows[match(d$GeneID, names(rows))]
	cases <- lapply(setNames(nm = unique(d$case)), .getCase)
	for (r in seq_len(nrow(d))) {
		cs <- cases[[d$case[r]]]
		i <- gi[[r]]
		if (!isTRUE(cs$eligible(b$Baseline[i])))
			stop("gene ", d$GeneID[r], " is not eligible for '", d$case[r], "'")
		if (!is.null(cs$isoform)) {
			a <- match(strsplit(d$isoform[r], ";", fixed = TRUE)[[1]], b$TranscriptID[i])
			if (!length(a) || anyNA(a) || anyDuplicated(a) || any(b$Baseline[i][a] <= 0))
				stop("'", d$case[r], "' of gene ", d$GeneID[r], " needs distinct expressed isoforms of the gene")
			if (!is.null(cs$size)) d$lfc[r] <- cs$size(b$Baseline[i], a)
		}
	}
	if (any(!is.finite(d$lfc))) stop("design lfc must be finite numbers")
	rownames(d) <- NULL
	d
}

.isoIndex <- function(b, i, isoform)
	if (is.na(isoform)) NA_integer_ else match(strsplit(isoform, ";", fixed = TRUE)[[1]], b$TranscriptID[i])

.centredLevels <- function(b, group, d, rows) {
	m <- matrix(b$Baseline, nrow(b), nlevels(group))
	gi <- rows[match(d$GeneID, names(rows))]
	lev <- match(d$level, levels(group))
	for (r in seq_len(nrow(d))) {
		cs <- .getCase(d$case[r])
		if (!isTRUE(cs$centre)) next
		i <- gi[[r]]
		m[i, lev[r]] <- cs$effect(b$Baseline[i], d$lfc[r], .isoIndex(b, i, d$isoform[r]))
	}
	x <- b$Baseline > 0
	E <- log2(m[x, , drop = FALSE] / b$Baseline[x])
	cols <- asplit(E, 2L)
	m[x, ] <- b$Baseline[x] * 2^(E - c(do.call(pmax, cols) + do.call(pmin, cols)) / 2)
	m
}

.applyDesign <- function(b, group, d, rows) {
	gi <- rows[match(d$GeneID, names(rows))]
	lev <- match(d$level, levels(group))
	cases <- lapply(setNames(nm = unique(d$case)), .getCase)
	iso <- lapply(seq_len(nrow(d)), function(r) .isoIndex(b, gi[[r]], d$isoform[r]))
	centre <- vapply(d$case, function(cs) isTRUE(cases[[cs]]$centre), logical(1))
	m <- .centredLevels(b, group, d, rows)
	for (r in which(!centre)) {
		i <- gi[[r]]
		cs <- cases[[d$case[r]]]
		if (!is.null(cs$size)) d$lfc[r] <- cs$size(m[i, 1L], iso[[r]])
		m[i, lev[r]] <- cs$effect(m[i, 1L], d$lfc[r], iso[[r]])
	}
	for (r in seq_len(nrow(d))) {
		i <- gi[[r]]
		if (all(m[i, lev[r]] == m[i, 1L]))
			stop("the '", d$case[r], "' of gene ", d$GeneID[r], " in level ", d$level[r], " changes nothing against the reference level", if (centre[r]) "" else " after the centring of the gene's expression effects")
	}
	list(m = m, design = d)
}
