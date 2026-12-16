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
	d
}

.checkDesign <- function(d, b, group, rows) {
	d <- as.data.frame(d, stringsAsFactors = FALSE)
	need <- c("GeneID", "level", "case", "lfc")
	if (!all(need %in% names(d)))
		stop("a design must have columns ", paste(need, collapse = ", "), " (and isoform)")
	if (is.null(d$isoform)) d$isoform <- rep(NA_character_, nrow(d))
	d <- d[, c(need, "isoform")]
	d$level <- as.character(d$level)
	if (any(!d$level %in% levels(group)[-1L]))
		stop("design levels must be non-reference levels of group: ", paste(levels(group)[-1L], collapse = ", "))
	if (any(!d$GeneID %in% names(rows))) stop("design genes must be genes of the baseline")
	if (anyDuplicated(d[, c("GeneID", "level")]))
		stop("a gene can have at most one design row per level")
	d$lfc <- suppressWarnings(as.numeric(d$lfc))
	gi <- rows[match(d$GeneID, names(rows))]
	cases <- lapply(setNames(nm = unique(d$case)), .getCase)
	for (r in seq_len(nrow(d))) {
		cs <- cases[[d$case[r]]]
		i <- gi[[r]]
		if (!isTRUE(cs$eligible(b$Baseline[i])))
			stop("gene ", d$GeneID[r], " is not eligible for '", d$case[r], "'")
		if (!is.null(cs$isoform)) {
			a <- match(strsplit(d$isoform[r], ";", fixed = TRUE)[[1]], b$TranscriptID[i])
			if (!length(a) || anyNA(a) || any(b$Baseline[i][a] <= 0))
				stop("'", d$case[r], "' of gene ", d$GeneID[r], " needs expressed isoforms of the gene")
			if (!is.null(cs$size)) d$lfc[r] <- cs$size(b$Baseline[i], a)
		}
	}
	if (any(!is.finite(d$lfc))) stop("design lfc must be finite numbers")
	rownames(d) <- NULL
	d
}

.applyDesign <- function(b, group, d, rows) {
	m <- matrix(b$Baseline, nrow(b), nlevels(group))
	gi <- rows[match(d$GeneID, names(rows))]
	lev <- match(d$level, levels(group))
	cases <- lapply(setNames(nm = unique(d$case)), .getCase)
	iso <- lapply(seq_len(nrow(d)), function(r) if (is.na(d$isoform[r])) NA_integer_ else match(strsplit(d$isoform[r], ";", fixed = TRUE)[[1]], b$TranscriptID[gi[[r]]]))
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
