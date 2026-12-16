makeLFC <- function(G, nlevels, prop = 0.1, lfc = 2, dist = "null") {
	if (!is.character(dist) || length(dist) != 1 || !dist %in% c("null", "uniform", "normal"))
		stop("dist must be one of \"null\", \"uniform\" or \"normal\": one family for every level")
	if (!is.numeric(prop) || anyNA(prop) || any(prop < 0 | prop > 1)) stop("prop must be in [0, 1]")
	if (!is.numeric(lfc) || any(!is.finite(lfc)) || any(lfc <= 0)) stop("lfc must be positive numbers")
	nl <- max(nlevels - 1, 0)
	for (x in list(prop, lfc)) {
		if (length(x) != 1 && length(x) != nl) stop("prop and lfc must have one value, or one per level after the first (", nl, ")")
	}
	out <- matrix(0, G, nlevels)
	if (nlevels > 1) {
		prop <- rep_len(prop, nl)
		lfc <- rep_len(lfc, nl)
		for (l in 2:nlevels) {
			i <- sample(G, round(prop[l - 1] * G))
			out[i, l] <- .drawLFC(length(i), lfc[l - 1], dist)
		}
	}
	out
}

.drawLFC <- function(n, lfc, dist) {
	switch(dist, null = sample(c(-lfc, lfc), n, replace = TRUE), uniform = stats::runif(n, -lfc, lfc), normal = stats::rnorm(n, 0, lfc))
}

.effectMatrix <- function(G, f, spec, name, what) {
	L <- nlevels(f)
	if (is.matrix(spec)) {
		if (!identical(dim(spec), c(as.integer(G), L))) stop(name, " matrix must be ngenes x nlevels(", what, ")")
		return(spec)
	}
	for (field in intersect(names(spec), c("prop", "lfc"))) {
		x <- spec[[field]]
		if (length(x) > 1 && !is.null(names(x))) {
			if (!setequal(names(x), levels(f)[-1])) stop(name, "$", field, " names must be the ", what, " levels after the first: ", paste(levels(f)[-1], collapse = ", "))
			spec[[field]] <- unname(x[levels(f)[-1]])
		}
	}
	do.call(makeLFC, c(list(G = G, nlevels = L), spec))
}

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
	structure(list(abundance = a, group = group, lfc = lfc, batch = batch, blfc = blfc, baseline = p, lfcVsFirst = lfcVsFirst, deVsFirst = lfcVsFirst != 0, size = unname(size)), class = "simAbundance")
}
