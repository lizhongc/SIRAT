source("preamble.R")
## dist is one family for every group
expectError(simAbundance(rep(LETTERS[1:4], each = 2), ngenes = 100, de = list(prop = 0.1, lfc = 2, dist = c("null", "uniform", "normal"))), "one family for every level")
## default baseline (basal) with G = its number of reference genes
stopifnot(nrow(simAbundance(rep("A", 2))$abundance) == 34544)

## structure, "reference" effects: columns sum to 1, DE genes change only their own group
set.seed(4)
a <- simAbundance(rep(c("A", "B", "C"), c(3, 3, 4)), ngenes = 500, effects = "reference")
stopifnot(inherits(a, "simAbundance"), identical(dim(a$abundance), c(500L, 10L)), near(colSums(a$abundance), rep(1, 10), 1e-12), all(a$abundance > 0))
stopifnot(identical(colnames(a$lfc), c("A", "B", "C")), identical(unname(a$deVsFirst), unname(a$lfc[, -1] != 0)), all(abs(a$lfc[a$lfc != 0]) == 2))
stopifnot(near(a$abundance[, 1], a$abundance[, 2], 1e-12))
r <- a$abundance[, 4] / a$abundance[, 1]
stopifnot(near(log2(r[a$lfc[, 2] != 0]) - log2(r[a$lfc[, 2] == 0][1]), a$lfc[a$lfc[, 2] != 0, 2], 1e-8))
a2 <- simAbundance(rep(c("A", "B"), each = 2), ngenes = 2000, de = list(prop = 0.3, lfc = 1, dist = "uniform"), effects = "reference")
stopifnot(all(abs(a2$lfc) <= 1), sum(a2$lfc[, 2] != 0) == 600)
# size S_i = sum_g p_g 2^(lfc + blfc): 1 for the reference group without batch
set.seed(6)
a <- simAbundance(rep(c("A", "B"), each = 3), ngenes = 1000, effects = "reference")
stopifnot(near(a$size[1:3], rep(1, 3), 1e-12), near(a$size[4], sum(a$baseline * 2^a$lfc[, 2]), 1e-12))
stopifnot(near(a$abundance[, 4], a$baseline * 2^a$lfc[, 2] / a$size[4], 1e-12))

## per-group de settings, named by level in any order or in level order
g3 <- rep(c("A", "B", "C"), each = 2)
set.seed(32)
a1 <- simAbundance(g3, ngenes = 2000, de = list(prop = c(C = 0.05, B = 0.1), lfc = c(C = 2, B = 1)))
set.seed(32)
stopifnot(identical(a1, simAbundance(g3, ngenes = 2000, de = list(prop = c(0.1, 0.05), lfc = c(1, 2)))))
stopifnot(identical(unname(colSums(a1$deVsFirst)), c(200, 100)), all(abs(a1$lfcVsFirst[a1$deVsFirst[, "C"], "C"]) == 2))
expectError(simAbundance(g3, ngenes = 100, de = list(prop = c(B = 0.1, D = 0.05))), "de$prop names must be the group levels after the first: B, C")

## batch effects add on the log2 scale; the group contrast is unaffected
set.seed(5)
g <- rep(c("A", "B"), each = 4)
b <- rep(c("b1", "b2"), 4)
ab <- simAbundance(g, ngenes = 1000, batch = b, be = list(prop = 0.5, lfc = 1, dist = "null"), effects = "reference")
stopifnot(identical(levels(ab$batch), c("b1", "b2")), all(ab$blfc[, 1] == 0), sum(ab$blfc[, 2] != 0) == 500, all(abs(ab$blfc[ab$blfc != 0]) == 1))
stopifnot(near(colSums(ab$abundance), rep(1, 8), 1e-12), near(ab$size[2], sum(ab$baseline * 2^ab$blfc[, 2]), 1e-12))
r <- log2(ab$abundance[, 2] / ab$abundance[, 1])   # same group, batches b1 and b2
stopifnot(near(r - r[ab$blfc[, 2] == 0][1], ab$blfc[, 2], 1e-8))
r <- log2(ab$abundance[, 5] / ab$abundance[, 1])   # same batch, groups A and B
stopifnot(near(r - r[ab$lfc[, 2] == 0][1], ab$lfc[, 2], 1e-8))
bm <- matrix(0, 1000, 2)   # user batch matrix in a confounded design
bm[1, 2] <- 2
ab <- simAbundance(g, ngenes = 1000, de = list(prop = 0), batch = rep(c("b1", "b2"), each = 4), be = bm, effects = "reference")
stopifnot(near(log2(ab$abundance[1, 5] / ab$abundance[1, 1]) - log2(ab$abundance[2, 5] / ab$abundance[2, 1]), 2, 1e-8))
ab <- simAbundance(g, ngenes = 1000)
stopifnot(is.null(ab$batch), is.null(ab$blfc))
expectError(simAbundance(g, ngenes = 1000, batch = b[1:4]), "batch")
expectError(simAbundance(g, ngenes = 1000, batch = b, be = matrix(0, 1000, 3)), "be matrix")

## user lfc matrix and user baseline
m <- matrix(0, 20, 2)
m[1, 2] <- 3
a <- simAbundance(rep(c("A", "B"), each = 2), ngenes = 20, baseline = rep(1, 20), de = m, effects = "reference")
stopifnot(near(unname(a$lfc), m, 1e-12), near(a$abundance[2, 3] / a$abundance[1, 3], 1 / 8, 1e-12))
expectError(simAbundance(rep(c("A", "B"), each = 2), ngenes = 20, de = matrix(0, 20, 3)), "de matrix")

## "centred" (default): each gene's effects centred on the midpoint of their range; contrasts and truth unchanged
set.seed(7)
ar <- simAbundance(g3, ngenes = 1000, de = list(prop = 0.2, lfc = 2), effects = "reference")
set.seed(7)
ac <- simAbundance(g3, ngenes = 1000, de = list(prop = 0.2, lfc = 2))
stopifnot(near(apply(ac$lfc, 1, max) + apply(ac$lfc, 1, min), rep(0, 1000), 1e-12), identical(ac$deVsFirst, ar$deVsFirst), identical(ac$lfcVsFirst, ar$lfcVsFirst))
one <- which(rowSums(ar$deVsFirst) == 1)[1]   # DE in one of three groups: -b/2, +b/2, -b/2 up to sign
stopifnot(near(sort(abs(ac$lfc[one, ])), c(1, 1, 1), 1e-12))
stopifnot(near(ac$lfc[, 2] - ac$lfc[, 1], ar$lfc[, 2] - ar$lfc[, 1], 1e-12), near(ac$lfc[, 3] - ac$lfc[, 1], ar$lfc[, 3] - ar$lfc[, 1], 1e-12))
r <- log2(ac$abundance[, 3] / ac$abundance[, 1])
stopifnot(near(r - r[rowSums(ac$deVsFirst) == 0][1], ac$lfc[, 2] - ac$lfc[, 1], 1e-8))
stopifnot(identical(colnames(ac$lfcVsFirst), c("B", "C")), identical(rownames(ac$lfcVsFirst), rownames(ac$lfc)), identical(unname(ar$lfcVsFirst), unname(ar$lfc[, -1])))
set.seed(8)
ab <- simAbundance(rep(c("A", "B"), each = 4), ngenes = 1000, batch = rep(c("b1", "b2"), 4))
stopifnot(near(rowSums(ab$blfc), rep(0, 1000), 1e-12), near(rowSums(ab$lfc), rep(0, 1000), 1e-12))
expectError(simAbundance(g3, ngenes = 10, effects = "middle"), "arg")

## one group, singleton groups, NA, unused factor levels
a <- simAbundance(rep("A", 3), ngenes = 50)
stopifnot(all(a$lfc == 0), identical(dim(a$lfcVsFirst), c(50L, 0L)), identical(dim(a$deVsFirst), c(50L, 0L)))
stopifnot(identical(dim(simAbundance(c("A", "B", "B", "C"), ngenes = 100)$abundance), c(100L, 4L)))
expectError(simAbundance(c("A", NA), ngenes = 10), "NA")
a <- simAbundance(factor(rep(c("A", "B"), each = 2), levels = c("A", "B", "C")), ngenes = 100, batch = factor(rep(c("b1", "b2"), 2), levels = c("b1", "b2", "b3")))
stopifnot(identical(colnames(a$lfc), c("A", "B")), identical(levels(a$group), c("A", "B")), identical(colnames(a$blfc), c("b1", "b2")))
stopifnot(identical(levels(simCounts(a, params = simParams(mean = c(A = -3, B = -2)))$samples$group), c("A", "B")))
cat("test-simAbundance: OK\n")
