# Base-R test script (no testthat). R CMD check runs this directly; any failed
# stopifnot() aborts with a non-zero status and fails the check.

library(SIRAT)

# --- helper: tiny synthetic GENCODE-style transcriptome -----------------------
rand_seq <- function(len) paste(sample(c("A", "C", "G", "T"), len, replace = TRUE),
                                collapse = "")

make_synth_fasta <- function(path, n.multi = 15L, n.single = 10L,
                             tx.per.multi = 3L, len = 600L) {
  tid <- 1L
  headers <- character(0)
  seqs <- character(0)
  emit <- function(g, t) {
    txid <- sprintf("ENSMUST%011d.1", tid)
    geneid <- sprintf("ENSMUSG%011d.1", g)
    h <- paste(txid, geneid, "-", "-",
               sprintf("Gene%d-%03d", g, t), sprintf("Gene%d", g),
               as.character(len), "protein_coding", sep = "|")
    tid <<- tid + 1L
    headers[[length(headers) + 1L]] <<- h
    seqs[[length(seqs) + 1L]] <<- rand_seq(len)
  }
  for (g in seq_len(n.multi)) for (t in seq_len(tx.per.multi)) emit(g, t)
  for (g in seq_len(n.single)) emit(n.multi + g, 1L)
  writeLines(paste0(">", unlist(headers), "\n", unlist(seqs)), path)
  invisible(sub("\\|.*$", "", unlist(headers)))
}

section <- function(msg) cat("\n== ", msg, " ==\n", sep = "")

# --- DE cases: the effect of each built-in case on one gene -------------------
section("DE cases: DTE, DTU, DTEDTU effects")
stopifnot(setequal(caseNames(), c("DTE", "DTU", "DTUswap", "DTEDTU")))
odds <- function(u) u / (1 - u)
set.seed(1)
for (i in 1:50) {
  B <- runif(4, 1, 10); l <- rnorm(1, 0, 2); a <- sample(4, 1)
  dte <- SIRAT:::.getCase("DTE")$effect(B, l, NA)
  stopifnot(isTRUE(all.equal(dte, B * 2^l)),                        # every isoform x 2^l
            isTRUE(all.equal(dte / sum(dte), B / sum(B))))          # usage kept
  dtu <- SIRAT:::.getCase("DTU")$effect(B, l, a)
  u <- B / sum(B); v <- dtu / sum(dtu)
  stopifnot(isTRUE(all.equal(sum(dtu), sum(B))),                    # gene total kept
            isTRUE(all.equal(log2(odds(v[a]) / odds(u[a])), l)),    # usage odds x 2^l
            isTRUE(all.equal(v[-a] / u[-a], rep(v[-a][1] / u[-a][1], 3))))  # others rescaled
  dd <- SIRAT:::.getCase("DTEDTU")$effect(B, l, a)
  stopifnot(isTRUE(all.equal(dd[a], B[a] * 2^l)), identical(dd[-a], B[-a]))
}
# eligibility: DTU and DTEDTU need two expressed isoforms, DTE an expressed gene
stopifnot(!SIRAT:::.getCase("DTU")$eligible(c(1, 0, 0)),
          SIRAT:::.getCase("DTU")$eligible(c(1, 0, 2)),
          !SIRAT:::.getCase("DTE")$eligible(c(0, 0)),
          SIRAT:::.getCase("DTE")$eligible(5))
err.cat <- tryCatch(SIRAT:::.getCase("NOPE"), error = function(e) conditionMessage(e))
stopifnot(grepl("unknown DE case", err.cat))
# DTUswap: the two most abundant isoforms swap; total kept; size = log2(B_b / B_a)
sw <- SIRAT:::.getCase("DTUswap")
B <- c(2, 9, 1, 5)
stopifnot(identical(sw$isoform(B), c(2L, 4L)), identical(sw$effect(B, 0, c(2L, 4L)), c(2, 5, 1, 9)),
          isTRUE(all.equal(sw$size(B, c(2L, 4L)), log2(5 / 9))),
          !sw$eligible(c(3, 3, 1)), !sw$eligible(c(4, 0, 0)), sw$eligible(c(3, 2, 0)))
# expression cases are centred across groups, usage cases are not
stopifnot(isTRUE(SIRAT:::.getCase("DTE")$centre), isTRUE(SIRAT:::.getCase("DTEDTU")$centre),
          isFALSE(SIRAT:::.getCase("DTU")$centre), isFALSE(SIRAT:::.getCase("DTUswap")$centre))
cat("OK\n")

fa <- tempfile(fileext = ".fa")
make_synth_fasta(fa, n.multi = 15L, n.single = 10L)
contigs <- SIRAT:::.readFasta(fa)
# a baseline data frame, as makeBaseline() returns it
make_bl <- function(b) data.frame(TranscriptID = contigs$TranscriptID, GeneID = contigs$GeneID,
                                  Baseline = b / sum(b), EffectiveLength = 500)
blc <- make_bl(runif(nrow(contigs), 1, 100))
st <- function(group, baseline = blc, ...)
  simTPM(baseline, group = group, params = simParams(var = trigamma(20)), ...)
de1 <- list(DTE = list(prop = 0.2, lfc = 1), DTU = list(prop = 0.3, lfc = 2),
            DTEDTU = list(prop = 0.2, lfc = 1))

# --- makeDesign: genes per case and level, effect distributions -----------------
section("makeDesign: per case and per level")
set.seed(2)
grp3 <- rep(c("A", "B", "C"), each = 2)
d <- makeDesign(blc, grp3, de1)
stopifnot(identical(names(d), c("GeneID", "level", "case", "lfc", "isoform")),
          setequal(d$level, c("B", "C")), !anyDuplicated(d[, c("GeneID", "level")]))
tab <- table(factor(d$case, names(de1)), d$level)
# eligible: DTE all 25 genes; DTU, DTEDTU the 15 multi-isoform genes
stopifnot(all(tab["DTE", ] == round(0.2 * 25)), all(tab["DTU", ] == round(0.3 * 15)),
          all(tab["DTEDTU", ] == round(0.2 * 15)),
          all(abs(d$lfc[d$case == "DTE"]) == 1), all(abs(d$lfc[d$case == "DTU"]) == 2),
          all(is.na(d$isoform[d$case == "DTE"])),
          all(contigs$GeneID[match(d$isoform[d$case != "DTE"], contigs$TranscriptID)] ==
              d$GeneID[d$case != "DTE"]))
# the levels are drawn independently
stopifnot(!identical(sort(d$GeneID[d$level == "B"]), sort(d$GeneID[d$level == "C"])))
# uniform and normal effects
set.seed(3)
du <- makeDesign(blc, c("A", "B"), list(DTE = list(prop = 1, lfc = 0.5, dist = "uniform")))
dn <- makeDesign(blc, c("A", "B"), list(DTE = list(prop = 1, lfc = 4, dist = "normal")))
stopifnot(nrow(du) == 25L, all(abs(du$lfc) <= 0.5), length(unique(du$lfc)) == 25L,
          nrow(dn) == 25L, sd(dn$lfc) > 1)
# "normal" has sd = lfc, as makeLFC
stopifnot(abs(sd(SIRAT:::.drawLFC(1e5, 2, "normal")) / 2 - 1) < 0.02)
# defaults, an empty design, and errors
dd0 <- makeDesign(blc, c("A", "B"), list(DTE = list(prop = 0.2)))
stopifnot(nrow(dd0) == 5L, all(abs(dd0$lfc) == 1), nrow(makeDesign(blc, c("A", "B"), list())) == 0L)
err.many <- tryCatch(makeDesign(blc, c("A", "B"), list(DTU = list(prop = 0.8), DTEDTU = list(prop = 0.5))),
                     error = function(e) conditionMessage(e))
stopifnot(grepl("level 'B': 8 'DTEDTU' genes are needed but only 3", err.many))
for (bad in list(list(DTE = list(prop = 2)), list(DTE = list(prop = 0.1, lfc = -1)),
                 list(DTE = list(prop = 0.1, dist = "x")), list(NOPE = list(prop = 0.1)),
                 list(DTE = list(prop = 0.1, dist = c("null", "uniform", "normal"))),
                 list(list(prop = 0.1))))
  stopifnot(inherits(tryCatch(makeDesign(blc, c("A", "B"), bad), error = function(e) e), "error"))
cat("OK\n")

# --- simTPM: design, lfc, status and TPM invariants --------------------------
section("simTPM: design, lfc, status + TPM invariants")
set.seed(11)
res <- st(rep(c("A", "B"), each = 3), de = de1)
stopifnot(inherits(res, "simTPM"),
          identical(dim(res$tpm), c(nrow(contigs), 6L)),
          identical(rownames(res$tpm), contigs$TranscriptID),
          identical(colnames(res$tpm), paste0(rep(c("A", "B"), each = 3), "_rep", 1:3)),
          isTRUE(all.equal(unname(colSums(res$tpm)), rep(1e6, 6))),
          isTRUE(all.equal(unname(colSums(res$mean)), rep(1e6, 2))),
          !anyNA(res$tpm), identical(colnames(res$lfc), c("A", "B")),
          identical(colnames(res$lfcVsFirst), "B"), identical(res$deVsFirst, res$lfcVsFirst != 0),
          identical(names(res$size), c("A", "B")))
# lfc is each group's effect against the baseline before rescaling: mean = baseline x
# 2^lfc / size; lfcVsFirst is the difference to the reference
M <- blc$Baseline * 2^res$lfc
stopifnot(isTRUE(all.equal(res$size, colSums(M))),
          isTRUE(all.equal(unname(res$mean), unname(1e6 * t(t(M) / res$size)))),
          isTRUE(all.equal(res$lfcVsFirst[, "B"], res$lfc[, "B"] - res$lfc[, "A"])),
          isTRUE(all.equal(unname(res$mean[, "B"] / res$mean[, "A"]),
                           unname(2^res$lfcVsFirst[, "B"] * res$size["A"] / res$size["B"]))))
# gene.status follows the design; a DTE gene has every isoform at its lfc against the
# reference, centred to -lfc / 2 and +lfc / 2; a DTU gene is not centred
for (r in seq_len(nrow(res$design))) {
  i <- contigs$GeneID == res$design$GeneID[r]
  l <- res$design$lfc[r]
  stopifnot(all(res$gene.status[i, "B"] == res$design$case[r]))
  if (res$design$case[r] == "DTE")
    stopifnot(isTRUE(all.equal(unname(res$lfcVsFirst[i, "B"]), rep(l, sum(i)))),
              isTRUE(all.equal(unname(res$lfc[i, , drop = FALSE]), matrix(c(-l, l) / 2, sum(i), 2, byrow = TRUE))))
  if (res$design$case[r] == "DTU") stopifnot(all(res$lfc[i, "A"] == 0))
}
stopifnot(sum(res$gene.status[!duplicated(contigs$GeneID), "B"] == "Null") == 25L - nrow(res$design))
out <- capture.output(print(res))
stopifnot(grepl("B vs A: DTE = 5, DTEDTU = 3, DTU = 4, Null = 13 genes", out[3]))
cat("OK\n")

section("simTPM: a given design table")
dt <- data.frame(GeneID = contigs$GeneID[c(1, 4, 7)], level = "B",
                 case = c("DTE", "DTU", "DTEDTU"), lfc = c(1.5, -2, 3),
                 isoform = c(NA, contigs$TranscriptID[5], contigs$TranscriptID[9]))
set.seed(12)
rd <- st(c("A", "B"), de = dt)
stopifnot(identical(rd$design, dt),
          isTRUE(all.equal(unname(rd$lfcVsFirst[c(1:3, 9), "B"]), c(1.5, 1.5, 1.5, 3))),
          all(rd$lfcVsFirst[7:8, "B"] == 0),
          isTRUE(all.equal(sum(blc$Baseline[4:6] * 2^rd$lfcVsFirst[4:6, "B"]), sum(blc$Baseline[4:6]))),
          all(rd$lfcVsFirst[-(1:9), "B"] == 0))
bad.d <- list(transform(dt, level = "A"), rbind(dt, dt[1, ]), transform(dt, case = "NOPE"),
              transform(dt, isoform = c(NA, NA, contigs$TranscriptID[9])),
              transform(dt, GeneID = c(contigs$GeneID[c(1, 4)], contigs$GeneID[46])),  # single-isoform gene
              dt[, c("GeneID", "level", "lfc")])
for (x in bad.d) stopifnot(inherits(tryCatch(st(c("A", "B"), de = x), error = function(e) e), "error"))
# DTUswap drawn: isoforms "a;b" are the top two, lfc is the implied log2(B_b / B_a)
set.seed(13)
ds <- makeDesign(blc, c("A", "B"), list(DTUswap = list(prop = 0.4, lfc = 9, dist = "uniform")))
stopifnot(nrow(ds) == 6L, all(ds$case == "DTUswap"))
for (r in seq_len(nrow(ds))) {
  i <- which(contigs$GeneID == ds$GeneID[r]); B <- blc$Baseline[i]
  top <- contigs$TranscriptID[i][order(B, decreasing = TRUE)[1:2]]
  stopifnot(identical(ds$isoform[r], paste(top, collapse = ";")),
            isTRUE(all.equal(ds$lfc[r], log2(sort(B, decreasing = TRUE)[2] / max(B)))))
}
rs <- st(c("A", "B"), de = ds)
for (r in seq_len(nrow(ds))) {
  i <- which(contigs$GeneID == ds$GeneID[r])
  stopifnot(isTRUE(all.equal(unname(sort(rs$lfcVsFirst[i, "B"]))[c(1, 3)], c(ds$lfc[r], -ds$lfc[r]))),
            sum(rs$deVsFirst[i, "B"]) == 2L)
}
# DTUswap given by hand: lfc may be NA (it is implied); one isoform is an error
dsg <- data.frame(GeneID = contigs$GeneID[1], level = "B", case = "DTUswap", lfc = NA,
                  isoform = paste(contigs$TranscriptID[1:2], collapse = ";"))
rg <- st(c("A", "B"), de = dsg)
stopifnot(isTRUE(all.equal(rg$design$lfc, log2(blc$Baseline[2] / blc$Baseline[1]))),
          isTRUE(all.equal(rg$lfcVsFirst[1:2, "B"], c(rg$design$lfc, -rg$design$lfc), check.attributes = FALSE)))
err.sw <- tryCatch(st(c("A", "B"), de = transform(dsg, isoform = contigs$TranscriptID[1])),
                   error = function(e) conditionMessage(e))
stopifnot(grepl("needs two isoforms", err.sw))
cat("OK\n")

section("simTPM: centred DTE / DTEDTU over 3 groups, usage cases on the reference")
tx <- contigs$TranscriptID
# gene 1 DTE in B; gene 2 DTEDTU in B and DTU in C; gene 3 DTE in B and DTUswap in C;
# gene 4 DTEDTU on isoform 10 in B and DTUswap of isoforms 10, 11 in C; gene 5 DTE +1 in
# B and in C; gene 6 DTE +1 in B and -1 in C
d3 <- data.frame(GeneID = contigs$GeneID[c(1, 4, 4, 7, 7, 10, 10, 13, 13, 16, 16)],
                 level = c("B", "B", "C", "B", "C", "B", "C", "B", "C", "B", "C"),
                 case = c("DTE", "DTEDTU", "DTU", "DTE", "DTUswap", "DTEDTU", "DTUswap",
                          "DTE", "DTE", "DTE", "DTE"),
                 lfc = c(1.5, 2, -1, 1, NA, -3, NA, 1, 1, 1, -1),
                 isoform = c(NA, tx[5], tx[6], NA, paste(tx[7:8], collapse = ";"), tx[10],
                             paste(tx[10:11], collapse = ";"), NA, NA, NA, NA))
set.seed(41)
r3c <- st(rep(c("A", "B", "C"), each = 2), de = d3)
L <- r3c$lfc; V <- r3c$lfcVsFirst
m3 <- blc$Baseline * 2^L                     # group abundances before the rescaling
stopifnot(
  # DTE 1.5 in B: centred on the midpoint to (-0.75, 0.75, -0.75); 1.5 against the
  # reference in B, 0 in C
  isTRUE(all.equal(unname(L[1:3, ]), matrix(c(-0.75, 0.75, -0.75), 3, 3, byrow = TRUE))),
  isTRUE(all.equal(unname(V[1:3, "B"]), rep(1.5, 3))), all(V[1:3, "C"] == 0),
  # gene 2: DTEDTU in B is centred, so it moves the reference too (-1); DTU in C keeps
  # the gene total of the reference and multiplies the usage odds of isoform 6 by 2^-1
  isTRUE(all.equal(unname(L[5, c("A", "B")]), c(-1, 1))), all(L[c(4, 6), "A"] == 0),
  isTRUE(all.equal(unname(V[4:6, "B"]), c(0, 2, 0))),
  isTRUE(all.equal(sum(m3[4:6, "C"]), sum(m3[4:6, "A"]))),
  isTRUE(all.equal(unname(log2(odds(m3[6, "C"] / sum(m3[4:6, "C"])) /
                               odds(m3[6, "A"] / sum(m3[4:6, "A"])))), -1)),
  # gene 3: DTE in B scales the reference; DTUswap in C keeps its baseline size
  isTRUE(all.equal(r3c$design$lfc[5], log2(blc$Baseline[8] / blc$Baseline[7]))),
  isTRUE(all.equal(unname(V[7:9, "C"]), c(r3c$design$lfc[5], -r3c$design$lfc[5], 0))),
  # gene 4: DTEDTU -3 in B puts isoform 10 of the reference at 2^1.5, so the DTUswap
  # size is that of the reference, not of the baseline
  isTRUE(all.equal(r3c$design$lfc[7], log2(blc$Baseline[11] / (2^1.5 * blc$Baseline[10])))),
  isTRUE(all.equal(unname(V[10:12, "C"]), c(r3c$design$lfc[7], -r3c$design$lfc[7], 0))),
  # gene 5, same sign in B and C: (-0.5, 0.5, 0.5); gene 6, opposite signs: (0, 1, -1)
  isTRUE(all.equal(unname(L[13:15, ]), matrix(c(-0.5, 0.5, 0.5), 3, 3, byrow = TRUE))),
  isTRUE(all.equal(unname(L[16:18, ]), matrix(c(0, 1, -1), 3, 3, byrow = TRUE))),
  isTRUE(all.equal(unname(V[13:18, ]), cbind(rep(1, 6), rep(c(1, -1), each = 3)))),
  # the other genes stay at the baseline; the status is exact
  all(L[-(1:18), ] == 0), all(V[-(1:18), ] == 0),
  identical(unname(colSums(r3c$deVsFirst)), c(14, 13)))
# centring keeps the group totals together: DTE 30% +-1 shifts the reference-at-baseline
# total by about log2(1 + 0.25 * 0.3), the centred totals by about 0
set.seed(42)
nb <- 20000L
bbig <- data.frame(TranscriptID = paste0("t", seq_len(nb)), GeneID = paste0("g", seq_len(nb)),
                   Baseline = rexp(nb))
rc <- simTPM(bbig, group = rep(c("A", "B"), each = 2),
             de = list(DTE = list(prop = 0.3, lfc = 1)), params = simParams(var = trigamma(20)))
shift.ref <- log2(sum(rc$baseline$Baseline * 2^rc$lfcVsFirst[, "B"]))
stopifnot(abs(log2(rc$size[["B"]] / rc$size[["A"]])) < 0.02, shift.ref > 0.07)
cat("OK\n")

section("unequal and unordered groups")
set.seed(12)
g <- factor(c("B", "A", "B", "B", "A", "B"), levels = c("A", "B"))
res2 <- st(g, de = de1)
stopifnot(ncol(res2$tpm) == 6L, !anyNA(res2$tpm),
          identical(colnames(res2$tpm),
                    c("B_rep1", "A_rep1", "B_rep2", "B_rep3", "A_rep2", "B_rep4")),
          identical(colnames(res2$mean), c("A", "B")))
err.na <- tryCatch(st(c("A", NA)), error = function(e) conditionMessage(e))
err.1 <- tryCatch(st(c("A", "A")), error = function(e) conditionMessage(e))
stopifnot(grepl("must not contain NA", err.na), grepl("at least two levels", err.1))
cat("OK\n")

# --- N-group engine: 3 groups ------------------------------------------------
section("N-group engine (3 groups)")
set.seed(31)
r3 <- st(grp3, de = de1)
stopifnot(ncol(r3$tpm) == 6L, ncol(r3$mean) == 3L, !anyNA(r3$tpm),
          identical(colnames(r3$deVsFirst), c("B", "C")),
          is.logical(r3$deVsFirst), all(colSums(r3$deVsFirst) > 0),
          all(table(r3$design$level) == 12L))
# a Null-only 3-group run: every group mean is the baseline
set.seed(32)
bb <- make_bl(runif(nrow(contigs), 1, 100))
r3n <- st(c("A", "B", "C"), baseline = bb, de = list())
for (g in seq_len(3))
  stopifnot(isTRUE(all.equal(unname(r3n$mean[, g]) / 1e6, bb$Baseline)),
            !any(r3n$deVsFirst), all(r3n$gene.status == "Null"))
cat("OK\n")

# --- simTPM: the baseline data frame is respected ----------------------------
section("baseline injection")
set.seed(21)
b <- make_bl(runif(nrow(contigs), 1, 1000))
sim_b <- function(bl) st(c("A", "A", "B", "B"), baseline = bl, de = list())
resb <- sim_b(b)
for (g in 1:2)
  stopifnot(isTRUE(all.equal(unname(resb$mean[, g]) / 1e6, b$Baseline)))
# rows follow the baseline; a shuffled baseline gives the same means by TranscriptID
o <- sample(nrow(b))
resb2 <- sim_b(b[o, ])
stopifnot(identical(rownames(resb2$tpm), b$TranscriptID[o]),
          isTRUE(all.equal(resb2$mean[b$TranscriptID, ], resb$mean)))
# a baseline without GeneID, or with negative values, is an error
err <- tryCatch(sim_b(b[, c("TranscriptID", "Baseline")]), error = function(e) conditionMessage(e))
stopifnot(grepl("GeneID", err))
bn <- b; bn$Baseline[1] <- -1
err <- tryCatch(sim_b(bn), error = function(e) conditionMessage(e))
stopifnot(grepl("non-negative", err))
cat("OK\n")

# --- DE case registry: a custom pluggable case --------------------------------
section("DE case registry")
registerCase("BIG", eligible = function(B) sum(B) > 0,
                   effect = function(B, lfc, a) 4 * B)          # fixed 4x, ignores lfc
stopifnot("BIG" %in% caseNames())
set.seed(3)
rbig <- st(c("A", "B"), de = list(BIG = list(prop = 0.2)))
stopifnot(all(rbig$design$case == "BIG"), nrow(rbig$design) == 5L,
          isFALSE(SIRAT:::.getCase("BIG")$centre),
          all(rbig$lfcVsFirst[rbig$deVsFirst[, "B"], "B"] == 2), all(rbig$lfc[, "A"] == 0))
stopifnot(inherits(tryCatch(registerCase("Null", function(B) TRUE, function(B, l, a) B),
                            error = function(e) e), "error"))
rm("BIG", envir = SIRAT:::.cases)
cat("OK\n")

# --- dispersion: the parametrisation of simParams() -------------------------
section("simParams + gene-wise factor")
d0 <- simParams()
stopifnot(inherits(d0, "simParams"), identical(d0$dist, "invchisq"),
          isTRUE(all.equal(d0$mean, log(0.04))), isTRUE(all.equal(d0$var, trigamma(5))),
          identical(d0$trend, "null"), identical(d0$unit, "transcript"), d0$k == 1,
          is.null(d0$noisy))
for (bad in list(list(var = -1), list(k = 0), list(mean = NA), list(trend = "x"),
                 list(unit = "exon"), list(noisy = 0)))
  stopifnot(inherits(tryCatch(do.call(simParams, bad), error = function(e) e), "error"))
# delta has log-mean 0 and log-variance var for both distributions
set.seed(5)
for (dd in c("invchisq", "lognormal")) {
  dl <- SIRAT:::.delta(simParams(dist = dd, var = 0.3), 2e5)
  stopifnot(abs(mean(log(dl))) < 0.01, abs(var(log(dl)) - 0.3) < 0.01)
}
# PTIII: log delta has mean 0, variance var and skewness s (s = 0: normal); the default
# s is that of invchisq with the same var
skew <- function(x) mean((x - mean(x))^3) / mean((x - mean(x))^2)^1.5
s0 <- SIRAT:::.invchisqSkewness(0.3)
stopifnot(abs(skew(log(SIRAT:::.delta(simParams(var = 0.3), 2e5))) - s0) < 0.05)
for (s in list(-1, 0, 1, NULL)) {
  ld <- log(SIRAT:::.delta(simParams(dist = "PTIII", var = 0.3, skewness = s), 2e5))
  stopifnot(abs(mean(ld)) < 0.01, abs(var(ld) - 0.3) < 0.01,
            abs(skew(ld) - if (is.null(s)) s0 else s) < 0.05)
}
stopifnot(is.null(simParams()$skewness),
          all(SIRAT:::.delta(simParams(dist = "PTIII", var = 0), 10) == 1),
          inherits(tryCatch(simParams(skewness = c(1, 2)), error = function(e) e), "error"))
stopifnot(all(SIRAT:::.delta(simParams(var = 0), 10) == 1),
          abs(2 * SIRAT:::.trigammaInverse(trigamma(5)) - 10) < 1e-8)   # var -> df = 10
cat("OK\n")

section("simTPM biological variation")
set.seed(71)
g4 <- rep(c("A", "B"), each = 2)
# gene-wise unit: the transcripts of a gene share one dispersion, in every sample
rg <- simTPM(blc, g4, de = list(), params = simParams(unit = "gene"))
stopifnot(all(tapply(rg$phi[, 1], contigs$GeneID, function(z) length(unique(z))) == 1L),
          all(rg$phi == rg$phi[, 1]))
rt <- simTPM(blc, g4, de = list(), params = simParams(unit = "transcript"))
stopifnot(length(unique(rt$phi[, 1])) == nrow(blc))
# one mean per group (matched by name) and a noisy sample
rm <- simTPM(blc, g4, de = list(),
             params = simParams(mean = c(B = log(0.09), A = log(0.01)), k = 3, noisy = 4))
stopifnot(isTRUE(all.equal(unname(rm$phi[, 3] / rm$phi[, 1]), rep(9, nrow(blc)))),
          isTRUE(all.equal(unname(rm$phi[, 4] / rm$phi[, 3]), rep(3, nrow(blc)))))
# inverse trend T = 1 + 1/mu, with mu the expected count at the stored library.size
ri <- simTPM(blc, g4, de = list(), library.size = 1e4, params = simParams(var = 0, trend = "inverse"))
mu <- 1e4 * blc$Baseline                       # equal effective lengths
stopifnot(isTRUE(all.equal(unname(ri$phi[, 1]), 0.04 * (1 + 1 / mu))),
          identical(ri$library.size, rep(1e4, 4)))
err.el <- tryCatch(simTPM(blc[, 1:3], g4, de = list(), params = simParams(trend = "inverse")),
                   error = function(e) conditionMessage(e))
stopifnot(grepl("EffectiveLength", err.el))
# library.size: one value or one per sample
stopifnot(identical(simTPM(blc, g4, de = list(), library.size = (1:4) * 1e6)$library.size, (1:4) * 1e6))
err.ls <- tryCatch(simTPM(blc, g4, de = list(), library.size = c(1, 2)),
                   error = function(e) conditionMessage(e))
stopifnot(grepl("one per sample", err.ls))
# a library size that rounds to 0 read pairs is refused here, not part-way through simFASTQ()
err.r0 <- tryCatch(simTPM(blc, g4, de = list(), library.size = 0.4), error = function(e) conditionMessage(e))
stopifnot(grepl("round to a whole number", err.r0))
cat("OK\n")

section("DE genes are chosen among expressed genes")
bz <- blc
silent <- contigs$GeneID %in% unique(contigs$GeneID)[1:5]   # 5 of the 15 multi-isoform genes
bz$Baseline[silent] <- 0
bz$Baseline <- bz$Baseline / sum(bz$Baseline)
set.seed(81)
# DTU: the 10 expressed multi-isoform genes; DTE: half of the 20 expressed genes
rz <- simTPM(bz, g4, de = list(DTU = list(prop = 1), DTE = list(prop = 0.5)))
stopifnot(all(rz$gene.status[silent, "B"] == "Null"), !any(rz$design$GeneID %in% contigs$GeneID[silent]),
          sum(rz$design$case == "DTU") == 10L, sum(rz$design$case == "DTE") == 10L)
err.n <- tryCatch(simTPM(bz, g4, de = list(DTU = list(prop = 1), DTEDTU = list(prop = 0.1))),
                  error = function(e) conditionMessage(e))
stopifnot(grepl("1 'DTEDTU' genes are needed but only 0", err.n))
cat("OK\n")

# --- abundance models: Poisson compounds and empirical Bayes draws ----------
# The model fits take minutes; run them with SIRAT_TEST_FITS=true.
fit.tests <- identical(Sys.getenv("SIRAT_TEST_FITS"), "true")
if (fit.tests) {
section("abundance models")
th <- c(0.5, -4, log(2), 7, log(2))
pk <- SIRAT:::.abPMF("LN2", th)
stopifnot(abs(sum(pk$low) + 1 - SIRAT:::.abCDF$LN2(log(1000.5), th) - 1) < 1e-4)
set.seed(91)
yy <- ifelse(runif(4000) < 0.6, rnorm(4000, -1, 1.5), rnorm(4000, 5, 1))
kk <- rpois(4000, exp(yy))
for (m in c("LN2", "Zipf")) {
  fm <- SIRAT:::.abFit(m, kk)
  stopifnot(identical(fm$model, m), is.finite(fm$logLik),
            length(fm$par) == length(SIRAT:::.abStart[[m]][[1]]))
}
f2 <- SIRAT:::.abFit("LN2", kk)
pp <- f2$par; if (pp[2] > pp[4]) pp <- c(-pp[1], pp[4:5], pp[2:3])
stopifnot(abs(plogis(pp[1]) - 0.6) < 0.05, abs(pp[4] - 5) < 0.2)
lam <- SIRAT:::.abPost(f2, kk)
stopifnot(length(lam) == 4000, all(lam >= 0),
          max(abs(log(lam[kk > 200] / kk[kk > 200]))) < 0.3)   # top genes keep their counts
for (m in c("LN2", "Zipf")) {                                # draws of log lambda
  fm <- SIRAT:::.abFit(m, kk)
  yd <- SIRAT:::.abDraw(fm, 1e5)
  stopifnot(abs(mean(yd > 2) - (1 - SIRAT:::.abCDF[[m]](2, fm$par))) < 0.01)
}
cat("OK\n")
} else cat("\n(abundance model fits skipped; set SIRAT_TEST_FITS=true to run them)\n")

# --- makeBaseline: observed, sets, the two stages ----------------------
section("makeBaseline: observed and protein_coding")
write_quant <- function(path, name, reads, efflen) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tpm <- reads / efflen
  write.table(data.frame(Name = name, Length = efflen + 100, EffectiveLength = efflen,
                         TPM = 1e6 * tpm / sum(tpm), NumReads = reads),
              path, sep = "\t", quote = FALSE, row.names = FALSE)
}
root1 <- tempfile("salmon1-")
nm1 <- c("T1|G1|-|-|-|-|1|protein_coding|", "T2|G1|-|-|-|-|1|retained_intron|",
         "T3|G2|-|-|-|-|1|protein_coding|", "T4|G3|-|-|-|-|1|protein_coding|")
el1 <- c(100, 200, 300, 100)
write_quant(file.path(root1, "s1", "quant.sf"), nm1, c(30, 10, 60, 0), el1)
b1 <- makeBaseline(root1, dist = "observed")   # set "all"
# a quantification with a single gene is an error (at least 2 genes are needed)
root0 <- tempfile("salmon0-")
write_quant(file.path(root0, "s1", "quant.sf"), nm1[1:2], c(30, 10), el1[1:2])
err0 <- tryCatch(makeBaseline(root0, dist = "observed"), error = function(e) conditionMessage(e))
stopifnot(is.character(err0), grepl("at least 2 genes", err0))
stopifnot(identical(names(b1), c("TranscriptID", "GeneID", "Baseline", "EffectiveLength")),
          identical(b1$TranscriptID, paste0("T", 1:4)),
          identical(b1$GeneID, c("G1", "G1", "G2", "G3")),
          isTRUE(all.equal(b1$Baseline, c(.3, .05, .2, 0) / .55)),   # salmon TPM shares
          isTRUE(all.equal(b1$EffectiveLength, el1)))
# protein_coding: G1 keeps its read share (0.4), all of it on T1
b1p <- makeBaseline(root1, dist = "observed", set = "protein_coding")
stopifnot(identical(b1p$TranscriptID, c("T1", "T3", "T4")),
          isTRUE(all.equal(b1p$Baseline, c(2/3, 1/3, 0))))
# two libraries: gene read shares averaged, isoform fractions pooled, then / length
write_quant(file.path(root1, "s2", "quant.sf"), nm1, c(10, 10, 0, 0), el1)
b2 <- makeBaseline(root1, dist = "observed")
pg <- (c(.4, .6) + c(1, 0)) / 2                        # G1, G2 (G3 never seen)
tau <- c(pg[1] * 40 / 60 / 100, pg[1] * 20 / 60 / 200, pg[2] / 300, 0)
stopifnot(isTRUE(all.equal(b2$Baseline, tau / sum(tau))))
# a gene whose kept transcripts have no reads splits equally
nm3 <- c("T1|G1|-|-|-|-|1|protein_coding|", "T2|G1|-|-|-|-|1|protein_coding|",
         "T3|G1|-|-|-|-|1|retained_intron|", "T4|G2|-|-|-|-|1|protein_coding|")
root3 <- tempfile("salmon3-")
write_quant(file.path(root3, "s1", "quant.sf"), nm3, c(0, 0, 50, 50), rep(100, 4))
b3 <- makeBaseline(root3, dist = "observed", set = "protein_coding")
stopifnot(isTRUE(all.equal(b3$Baseline, c(.25, .25, .5))))
# effective length 0 gives baseline 0, the others stay finite
root5 <- tempfile("salmon5-")
write_quant(file.path(root5, "s1", "quant.sf"), nm1, c(30, 10, 60, 5), c(100, 0, 300, 100))
b5 <- makeBaseline(root5, dist = "observed")
stopifnot(all(is.finite(b5$Baseline)), b5$Baseline[2] == 0,
          isTRUE(all.equal(sum(b5$Baseline), 1)))
# the GTF is not read when the salmon names give genes and biotypes: a release that
# does not exist, in an empty cache, would fail if it were downloaded
b6 <- makeBaseline(root1, dist = "observed", set = "protein_coding", assembly = "mm39",
                         release = "NO-SUCH-RELEASE", cache = tempfile("nocache-"))
stopifnot(identical(b6$TranscriptID, c("T1", "T3", "T4")))
# errors: unknown dist, mismatched transcript sets, empty directory
stopifnot(inherits(tryCatch(makeBaseline(root1, dist = "nope"), error = function(e) e), "error"))
write_quant(file.path(root1, "s2", "quant.sf"), nm1[1:3], c(1, 1, 1), el1[1:3])
err2 <- tryCatch(makeBaseline(root1), error = function(e) conditionMessage(e))
stopifnot(grepl("same transcript set", err2))
empty <- tempfile("empty-"); dir.create(empty)
err3 <- tryCatch(makeBaseline(empty), error = function(e) conditionMessage(e))
stopifnot(grepl("no 'quant.sf'", err3))
# several inputs: folders and quant.sf files, the same as their parent folder
rootV <- tempfile("salmonV-")
write_quant(file.path(rootV, "s1", "quant.sf"), nm1, c(30, 10, 60, 0), el1)
write_quant(file.path(rootV, "s2", "quant.sf"), nm1, c(10, 10, 5, 3), el1)
bv <- makeBaseline(c(file.path(rootV, "s1"), file.path(rootV, "s2", "quant.sf")),
                   dist = "observed")
stopifnot(identical(bv, makeBaseline(rootV, dist = "observed")),
          !identical(bv, makeBaseline(file.path(rootV, "s1"), dist = "observed")))
err.v <- tryCatch(makeBaseline(c(rootV, tempfile()), dist = "observed"),
                  error = function(e) conditionMessage(e))
stopifnot(grepl("does not exist", err.v))
# the built-in quantifications (GSE172421 H1975, GENCODE 48-50; GSE227748 Basal, M38-M39) are
# downloaded on first use: these checks run only when SIRAT_BASELINE_URL gives where from
# (e.g. file:///<dev folder>/data-raw/baselines), into a temporary cache
if (nzchar(Sys.getenv("SIRAT_BASELINE_URL"))) {
old.opt <- options(SIRAT.baselineURL = Sys.getenv("SIRAT_BASELINE_URL"))
old.env <- Sys.getenv("R_USER_CACHE_DIR")
Sys.setenv(R_USER_CACHE_DIR = tempfile("sirat-cache-"))
bb <- makeBaseline(dist = "observed", release = "49")
stopifnot(nrow(bb) == 181852L, length(unique(bb$GeneID)) == 34816L,
          isTRUE(all.equal(sum(bb$Baseline), 1)), all(grepl("^ENST", bb$TranscriptID)),
          nrow(makeBaseline(dist = "observed", release = "49", set = "protein_coding")) <
            nrow(bb),
          identical(makeBaseline(dist = "observed", release = 49), bb))
for (r in c("48", "50")) {
  br <- makeBaseline(dist = "observed", release = r)
  stopifnot(isTRUE(all.equal(sum(br$Baseline), 1)), all(grepl("^ENST", br$TranscriptID)))
}
stopifnot(identical(makeBaseline(dist = "observed"), br))   # default: hg38, newest (50)
for (r in c("M38", "M39")) {
  bm <- makeBaseline(dist = "observed", assembly = "mm39", release = r)
  stopifnot(isTRUE(all.equal(sum(bm$Baseline), 1)), all(grepl("^ENSMUST", bm$TranscriptID)))
}
stopifnot(identical(makeBaseline(dist = "observed", assembly = "mm39"), bm))   # newest: M39
for (a in list(list(release = "47"), list(release = "M39"),
               list(assembly = "mm39", release = "39"))) {
  err.b <- tryCatch(do.call(makeBaseline, c(list(dist = "observed"), a)),
                    error = function(e) conditionMessage(e))
  stopifnot(grepl("no built-in quantification .*available:", err.b))
}
options(old.opt)
Sys.setenv(R_USER_CACHE_DIR = old.env)
}
# the download is checked: a file with the wrong md5 is deleted and is an error
fake <- tempfile("fake-release-"); dir.create(fake)
writeLines("not a quantification", file.path(fake, "GSE227748-Basal-gencodeM39.rds"))
old.opt <- options(SIRAT.baselineURL = paste0("file://", fake))
fcache <- tempfile("sirat-cache-")
err.md5 <- tryCatch(makeBaseline(dist = "observed", assembly = "mm39", cache = fcache),
                    error = function(e) conditionMessage(e))
options(old.opt)
stopifnot(grepl("md5 mismatch", err.md5), !file.exists(file.path(fcache, "GSE227748-Basal-gencodeM39.rds")))
cat("OK\n")

section("makeBaseline: GT (and EB, LN2, Zipf with SIRAT_TEST_FITS=true)")
set.seed(101)
ng <- 300
gidS <- rep(sprintf("G%03d", seq_len(ng)), each = 2)
tidS <- sprintf("T%04d", seq_along(gidS))
nmS <- paste(tidS, gidS, "-", "-", "-", "-", "500",
             rep(c("protein_coding", "retained_intron"), ng), "", sep = "|")
lamg <- exp(ifelse(runif(ng) < 0.6, rnorm(ng, -1, 1.5), rnorm(ng, 5, 1)))
lamg[1:30] <- 0                                        # never-seen genes
rootS <- tempfile("salmonS-")
readsS <- list()
for (s in c("s1", "s2")) {
  readsS[[s]] <- rpois(length(tidS), rep(lamg, each = 2) * c(0.8, 0.2))
  write_quant(file.path(rootS, s, "quant.sf"), nmS, readsS[[s]], rep(400, length(tidS)))
}
gtot <- tapply(readsS$s1 + readsS$s2, gidS, sum)
big <- names(gtot)[gtot > 400]
for (d in c("observed", "GT", if (fit.tests) c("EB", "LN2", "Zipf"))) {
  set.seed(1)
  bd <- makeBaseline(rootS, dist = d)
  gs <- tapply(bd$Baseline, bd$GeneID, sum)
  stopifnot(nrow(bd) == length(tidS), isTRUE(all.equal(sum(bd$Baseline), 1)),
            all(bd$Baseline >= 0), all(gs[gtot == 0] == 0), all(gs[gtot > 0] > 0))
  if (d %in% c("GT", "EB")) {                          # gene identity: big genes keep their share
    obs <- tapply(makeBaseline(rootS, dist = "observed")$Baseline, bd$GeneID, sum)
    stopifnot(max(abs(log(gs[big] / obs[big]))) < 0.2)
  }
  set.seed(1)
  stopifnot(identical(makeBaseline(rootS, dist = d), bd))   # reproducible
}
cat("OK\n")

# --- Good-Turing (base R): probability-vector + unseen-mass invariants -------
section("Good-Turing (base R)")
set.seed(52)
gtc <- matrix(rpois(500 * 3, lambda = rep(2^rnorm(500, 2, 2), 3)), 500, 3)
stopifnot(any(gtc == 0))                                   # zeros present for P0
p <- SIRAT:::.goodTuringProportions(gtc)
stopifnot(all(abs(colSums(p) - 1) < 1e-8))                 # each column sums to 1
P0 <- sum(p[gtc[, 1] == 0, 1])                             # mass of the unseen genes
stopifnot(isTRUE(all.equal(P0, sum(gtc[, 1] == 1) / sum(gtc[, 1]))))  # P0 = N1/N
cat("OK\n")

# --- GENCODE reference: parse-via-cache, URL builder, error paths -------------
section("GENCODE reference internals")
gtf_row <- function(feature, attrs)
  paste("chr1", "HAVANA", feature, "1", "100", ".", "+", ".", attrs, sep = "\t")

# The online-only annotation functions download the GTF for an assembly + release and
# check the cache first, so seed a synthetic GTF into a cache dir under the name a
# (fake) release resolves to -> the functions find it offline, no network.
seed_cache <- function(lines, assembly = "mm39", release = "TEST") {
  cache <- tempfile("sirat-cache-"); dir.create(cache)
  gz <- file.path(cache, basename(SIRAT:::.gencodeURL(assembly, release)))
  con <- gzfile(gz, "w"); writeLines(lines, con); close(con)
  cache
}

gtf_lines <- c(
  "##description: test",
  gtf_row("gene", 'gene_id "G1";'),
  gtf_row("transcript",
          'gene_id "G1"; transcript_id "ENSMUST00000000001.5"; transcript_type "protein_coding";'),
  gtf_row("exon", 'gene_id "G1"; transcript_id "ENSMUST00000000001.5";'),
  gtf_row("transcript",
          'gene_id "G2"; transcript_id "ENSMUST00000000002.3"; transcript_type "lncRNA";'),
  gtf_row("transcript",
          'gene_id "G3"; transcript_id "ENSMUST00000000003.1"; transcript_type "miRNA";'))
refcache <- seed_cache(gtf_lines)

# .gencodeTable parses the (seeded) annotation
all.tx <- SIRAT:::.gencodeTable("mm39", "TEST", refcache)$TranscriptID
stopifnot(setequal(all.tx, c("ENSMUST00000000001.5", "ENSMUST00000000002.3",
                             "ENSMUST00000000003.1")))

# the parsed table is cached alongside the GTF (.rds) and carries the GeneID column
rds <- file.path(refcache, "gencode.vTEST.annotation.txids.rds")
stopifnot(file.exists(rds), !is.null(readRDS(rds)$GeneID))

# internal parser handles plain and .gz identically
plain <- tempfile(fileext = ".gtf"); writeLines(gtf_lines, plain)
gz <- tempfile(fileext = ".gtf.gz"); con <- gzfile(gz, "w"); writeLines(gtf_lines, con); close(con)
stopifnot(identical(SIRAT:::.parseGTFtable(plain), SIRAT:::.parseGTFtable(gz)))

# URL builder (no network)
stopifnot(
  identical(SIRAT:::.gencodeURL("mm39", "M36"),
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/gencode.vM36.annotation.gtf.gz"),
  identical(SIRAT:::.gencodeURL("hg38", "47"),
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.annotation.gtf.gz"))

# release required -> errors before any download
err.rel <- tryCatch(SIRAT:::.gencodeGTF("mm39", NULL, refcache), error = function(e) conditionMessage(e))
stopifnot(grepl("specify the GENCODE 'release'", err.rel))

cat("OK\n")

# --- makeBaseline: canonical and MANE sets from GTF tags ---------------
section("makeBaseline: canonical and MANE")
tag_lines <- c(
  gtf_row("transcript", 'gene_id "G1"; transcript_id "T1"; transcript_type "protein_coding"; tag "basic"; tag "Ensembl_canonical"; tag "MANE_Select";'),
  gtf_row("transcript", 'gene_id "G1"; transcript_id "T2"; transcript_type "retained_intron";'),
  gtf_row("transcript", 'gene_id "G2"; transcript_id "T3"; transcript_type "protein_coding"; tag "Ensembl_canonical";'),
  gtf_row("transcript", 'gene_id "G3"; transcript_id "T4"; transcript_type "protein_coding"; tag "Ensembl_canonical";'))
tagcache <- seed_cache(tag_lines, assembly = "hg38")
tt <- SIRAT:::.gencodeTable("hg38", "TEST", tagcache)
stopifnot(identical(tt$canonical, c(TRUE, FALSE, TRUE, TRUE)),
          identical(tt$MANE, c(TRUE, FALSE, FALSE, FALSE)))
root4 <- tempfile("salmon4-")
write_quant(file.path(root4, "s1", "quant.sf"), nm1, c(30, 10, 60, 0), el1)
bc <- makeBaseline(root4, dist = "observed", set = "canonical", assembly = "hg38", release = "TEST",
                         cache = tagcache)
stopifnot(identical(bc$TranscriptID, c("T1", "T3", "T4")),
          isTRUE(all.equal(bc$Baseline, c(2/3, 1/3, 0))))
bm <- makeBaseline(root4, dist = "observed", set = "MANE", assembly = "hg38", release = "TEST",
                         cache = tagcache)
stopifnot(identical(bm$TranscriptID, "T1"), isTRUE(all.equal(bm$Baseline, 1)))
err.g <- tryCatch(makeBaseline(root4, set = "canonical"), error = function(e) conditionMessage(e))
stopifnot(grepl("needs 'assembly' and 'release'", err.g))
nomane <- seed_cache(tag_lines[-1], assembly = "mm39")
err.m <- tryCatch(makeBaseline(root4, set = "MANE", assembly = "mm39", release = "TEST",
                                     cache = nomane), error = function(e) conditionMessage(e))
stopifnot(grepl("no transcripts in set 'MANE'", err.m))
# salmon transcripts missing from the GTF (another release): a warning, not an error
warns <- function(expr) {
  w <- character(0)
  val <- withCallingHandlers(expr, warning = function(m) {
    w <<- c(w, conditionMessage(m)); invokeRestart("muffleWarning") })
  list(value = val, warnings = w)
}
moved <- seed_cache(sub('"T3"', '"T3x"', tag_lines))          # T3 has another ID in the GTF
r <- warns(makeBaseline(root4, dist = "observed", set = "canonical", assembly = "mm39",
                        release = "TEST", cache = moved))
stopifnot(identical(r$value$TranscriptID, c("T1", "T4")),     # G2 lost, with a warning
          any(grepl("1 of 4 salmon transcripts are not in GENCODE mm39 release TEST", r$warnings)),
          any(grepl("1 gene\\(s\\) have no 'canonical' transcript", r$warnings)))
none <- seed_cache(gsub('"T([0-9])"', '"X\\1"', tag_lines))  # no ID matches
err.none <- tryCatch(makeBaseline(root4, dist = "observed", set = "canonical", assembly = "mm39",
                                  release = "TEST", cache = none), error = function(e) conditionMessage(e))
stopifnot(grepl("none of the 4 salmon transcripts are in GENCODE", err.none))
# plain salmon IDs: genes and biotypes from the GTF; a missing transcript is its own
# gene and not protein-coding
root7 <- tempfile("salmon7-")
write_quant(file.path(root7, "s1", "quant.sf"), paste0("T", 1:4), c(30, 10, 60, 20), el1)
r7 <- warns(makeBaseline(root7, dist = "observed", assembly = "mm39", release = "TEST", cache = moved))
stopifnot(identical(r7$value$GeneID, c("G1", "G1", "T3", "G3")), length(r7$warnings) == 1L)
r8 <- warns(makeBaseline(root7, dist = "observed", set = "protein_coding", assembly = "mm39",
                         release = "TEST", cache = moved,
                         tx2gene = data.frame(paste0("T", 1:4), c("G1", "G1", "G2", "G3"))))
stopifnot(identical(r8$value$TranscriptID, c("T1", "T4")), length(r8$warnings) == 1L)
cat("OK\n")

# --- backgroundSequences: intronic, intergenic and rRNA records ----------------
section("backgroundSequences: records, strands, intergenic segments, 45S, shares line")
set.seed(11)
bg_chr <- list(chr1 = rand_seq(14000), chrM = rand_seq(2000), chr2 = rand_seq(10000))
substr(bg_chr$chr1, 6001, 6050) <- strrep("N", 50)                    # a gap inside an intergenic region
bg_genome <- tempfile(fileext = ".fa.gz")
con <- gzfile(bg_genome, "w")
for (ch in names(bg_chr)) {
  s <- bg_chr[[ch]]
  s <- paste0(substr(s, 1, 2000), tolower(substr(s, 2001, 2500)), substr(s, 2501, nchar(s)))   # soft-masked
  writeLines(c(paste0(">", ch, " test"), substring(s, seq(1, nchar(s), 60), pmin(seq(60, nchar(s) + 59, 60), nchar(s)))), con)
}
close(con)
bg_g <- function(chr, feature, s, e, strand, attrs)
  paste(chr, "HAVANA", feature, s, e, ".", strand, ".", attrs, sep = "\t")
bg_gene <- function(chr, s, e, strand, id, type, name)
  bg_g(chr, "gene", s, e, strand, sprintf('gene_id "%s"; gene_type "%s"; gene_name "%s";', id, type, name))
bg_tx <- function(chr, s, e, strand, gid, tid)
  bg_g(chr, "transcript", s, e, strand, sprintf('gene_id "%s"; transcript_id "%s"; transcript_type "x";', gid, tid))
bg_cache <- seed_cache(c("##background fixture",
  bg_gene("chr1", 1001, 4000, "+", "G1.1", "protein_coding", "g1"),
  bg_tx("chr1", 1001, 4000, "+", "G1.1", "T1.1"), bg_tx("chr1", 1501, 3000, "+", "G1.1", "T1.2"),
  bg_gene("chr1", 8001, 11000, "-", "G2.1", "protein_coding", "g2"),
  bg_tx("chr1", 8001, 11000, "-", "G2.1", "T2.1"),
  bg_gene("chr2", 2001, 5000, "+", "G3.1", "lncRNA", "g3"),
  bg_tx("chr2", 2001, 5000, "+", "G3.1", "T3.1"),
  bg_gene("chr2", 7001, 7120, "-", "G4.1", "rRNA", "g4"),
  bg_gene("chr2", 9001, 9100, "+", "G5.1", "rRNA_pseudogene", "g5"),
  bg_gene("chrM", 101, 1000, "+", "G6.1", "Mt_rRNA", "g6")), assembly = "hg38", release = "TEST")
rdna <- rand_seq(1300)
writeLines(c(">U13369.1 test", rdna), file.path(bg_cache, "U13369.1_1-13314.fa"))   # the 45S unit, cached
rc <- function(x) intToUtf8(rev(utf8ToInt(chartr("ACGT", "TGCA", x))))
bgf <- tempfile(fileext = ".fa.gz")
stopifnot(identical(backgroundSequences(bg_genome, bgf, "hg38", "TEST", segments = 10, segment.length = 500,
                                        cache = bg_cache), bgf))
x <- readLines(bgf)
hd <- sub("^>", "", x[startsWith(x, ">")])
sq <- setNames(x[!startsWith(x, ">")], sub(" .*", "", hd[-1]))
stopifnot(identical(hd[1], "#shares intronic=0.05 intergenic=0.002 rRNA=0.004"),
          length(sq) == length(hd) - 1L)
# intronic: the gene spans of protein-coding genes on the gene's strand (soft masking removed), listing its transcripts
stopifnot(identical(grep("^intronic", hd, value = TRUE),
                    c("intronic.G1.1 g1 chr1:1001-4000:+ T1.1,T1.2", "intronic.G2.1 g2 chr1:8001-11000:- T2.1")),
          identical(sq[["intronic.G1.1"]], substr(bg_chr$chr1, 1001, 4000)),
          identical(sq[["intronic.G2.1"]], rc(substr(bg_chr$chr1, 8001, 11000))))
# rRNA: the 45S unit only (rRNA and Mt_rRNA genes are transcripts of the transcriptome)
stopifnot(identical(grep("^rRNA", hd, value = TRUE), "rRNA.U13369.1 RNA45S U13369.1:1-13314:+"),
          identical(sq[["rRNA.U13369.1"]], rdna))
# intergenic: segments of segment.length between the genes of the primary chromosomes, without N, forward strand
ig <- grep("^intergenic", hd, value = TRUE)
pos <- regmatches(ig, regexec("^intergenic\\.(chr[0-9]+)\\.([0-9]+) (chr[0-9]+):([0-9]+)-([0-9]+)$", ig))
ch <- vapply(pos, `[`, "", 2); st <- as.integer(vapply(pos, `[`, "", 3)); en <- as.integer(vapply(pos, `[`, "", 6))
gaps <- data.frame(chr = c("chr1", "chr2", "chr2"), s = c(4001, 5001, 7121), e = c(8000, 7000, 9000))
inside <- mapply(function(c, a, b) any(gaps$chr == c & gaps$s <= a & gaps$e >= b), ch, st, en)
stopifnot(length(ig) >= 7L, length(ig) < 10L,                     # 10 evenly spaced, those over the N run dropped
          all(vapply(pos, length, 0L) == 6L), all(en - st + 1L == 500L), all(inside),
          identical(unname(sq[sub(" .*", "", ig)]), unname(mapply(function(c, a, b) substr(bg_chr[[c]], a, b), ch, st, en))),
          !any(grepl("[^ACGT]", sq)))
# the shares and the gene types are arguments; the same input gives the same file
bgf2 <- tempfile(fileext = ".fa.gz")
backgroundSequences(bg_genome, bgf2, "hg38", "TEST", intronic = 0.3, intergenic = 0, rRNA = 0.02,
                    gene.types = c("protein_coding", "lncRNA"), segments = 10, segment.length = 500, cache = bg_cache)
x2 <- readLines(bgf2)
stopifnot(identical(x2[1], ">#shares intronic=0.3 intergenic=0 rRNA=0.02"),
          "intronic.G3.1" %in% sub("^>(\\S+).*", "\\1", x2))
bgf3 <- tempfile(fileext = ".fa.gz")
backgroundSequences(bg_genome, bgf3, "hg38", "TEST", segments = 10, segment.length = 500, cache = bg_cache)
stopifnot(identical(readLines(bgf3), x))
err.sh <- tryCatch(backgroundSequences(bg_genome, tempfile(), "hg38", "TEST", intronic = 0.9, intergenic = 0.1,
                                       cache = bg_cache), error = function(e) conditionMessage(e))
stopifnot(grepl("less than 1", err.sh))
cat("OK\n")

# --- simFASTQ: smoke + backend reproducibility -------------------------------
{
  section("simFASTQ smoke (FASTA transcripts outside the baseline get TPM 0)")
  ids <- make_synth_fasta(fa, n.multi = 15L, n.single = 10L)
  ctg <- SIRAT:::.readFasta(fa)
  keep <- ctg$TranscriptID %in% ids[seq_len(50)]          # 5 FASTA transcripts not simulated
  blf <- data.frame(TranscriptID = ctg$TranscriptID[keep], GeneID = ctg$GeneID[keep],
                    Baseline = runif(sum(keep)), EffectiveLength = 400)
  dest <- tempfile("sirat-smoke-")
  set.seed(7)
  tp <- simTPM(blf, group = rep(c("A", "B"), each = 2), de = de1, library.size = 2000)
  files <- simFASTQ(tp, transcript.file = fa, output.dir = dest)
  stopifnot(all(file.exists(files)))
  # a finished run returns before the FASTA is read (a missing FASTA is fine)
  again <- suppressMessages(simFASTQ(tp, transcript.file = tempfile(fileext = ".fa"), output.dir = dest))
  stopifnot(identical(unname(again), unname(files[names(again)])))
  counts <- read.delim(files["counts"])            # base read auto-gunzips .gz
  count.cols <- setdiff(names(counts), c("TranscriptID", "Length", "GeneID"))
  stopifnot(identical(counts$TranscriptID, ctg$TranscriptID),   # FASTA order
            !anyNA(counts[, count.cols]),
            all(colSums(counts[, count.cols]) == 2000),   # tp$library.size honoured
            all(counts[!keep, count.cols] == 0),
            length(list.files(dest, pattern = "fastq.gz$")) == 8L)
  # truth files: lfc, status per non-reference level, design
  lf <- read.delim(files["lfc"]); tsf <- read.delim(files["transcript"])
  gsf <- read.delim(files["gene"]); dsf <- read.delim(files["design"])
  stopifnot(identical(names(tsf), c("TranscriptID", "B")), identical(names(gsf), c("GeneID", "B")),
            identical(names(lf), c("TranscriptID", "Length", "GeneID", "B")),
            isTRUE(all.equal(lf$B[keep], unname(tp$lfcVsFirst[, "B"]))), all(is.na(lf$B[!keep])),
            identical(tsf$B[keep], as.integer(tp$deVsFirst[, "B"])),
            identical(sort(gsf$GeneID[!is.na(gsf$B) & gsf$B != "Null"]), sort(tp$design$GeneID)),
            nrow(dsf) == nrow(tp$design), all(dsf$case == tp$design$case))
  tpm.file <- read.delim(files["tpm"])
  stopifnot(isTRUE(all.equal(as.matrix(tpm.file[keep, count.cols]), unname(tp$tpm),
                             check.attributes = FALSE)),   # tpm written = tpm simulated
            all(tpm.file[!keep, count.cols] == 0))
  r1 <- list.files(dest, pattern = "_R1\\.fastq\\.gz$", full.names = TRUE)[1]
  stopifnot(nchar(readLines(r1, n = 2)[2]) == 150L)   # default novaseqx-150 profile
  err.tp <- tryCatch(simFASTQ(list(), transcript.file = fa, output.dir = dest), error = function(e) conditionMessage(e))
  bad <- rbind(blf, data.frame(TranscriptID = "NOPE", GeneID = "G0", Baseline = 1, EffectiveLength = 400))
  tpb <- simTPM(bad, group = c("A", "B"), de = list())
  err.fa <- tryCatch(simFASTQ(tpb, transcript.file = fa, output.dir = tempfile()), error = function(e) conditionMessage(e))
  stopifnot(grepl("made by simTPM", err.tp), grepl("absent from the FASTA", err.fa))
  # library.size per sample comes from simTPM
  tpl <- simTPM(blf, group = c("A", "B"), de = list(),
                library.size = c(1000, 3000))
  dl <- tempfile("sirat-ls-")
  cl <- read.delim(simFASTQ(tpl, transcript.file = fa, output.dir = dl)["counts"])
  stopifnot(all(unname(colSums(cl[, -(1:3)])) == c(1000, 3000)))
  cat("OK\n")

  section("simFASTQ keeps extra simBulk outputs (... passed through)")
  stopifnot(identical(names(files), names(SIRAT:::.outputPaths(dest))))
  tg <- read.delim(files["targets"])
  stopifnot(identical(names(tg), c("sample", "R1", "R2", "adapter.dimers")),
            identical(tg$sample, colnames(tp$tpm)), all(file.exists(file.path(dest, tg$R1))),
            identical(tg$R1, paste0(tg$sample, "_R1.fastq.gz")),          # file names in output.dir
            identical(tg$R2, paste0(tg$sample, "_R2.fastq.gz")))
  dx <- tempfile("sirat-extra-")
  set.seed(3)
  fx <- simFASTQ(tp, transcript.file = fa, output.dir = dx,
                 degradation.rate = 0.05, duplication.rate = 0.3,
                 optical.duplication.rate = 0.05, umi.length = 8)
  stopifnot(all(c("effectivelength", "noptical", "nmolecules", "nobserved") %in% names(fx)),
            all(file.exists(fx)))
  nm <- read.delim(fx["nmolecules"]); no <- read.delim(fx["nobserved"])
  stopifnot(identical(names(nm), names(counts)),
            all(no[, count.cols] <= nm[, count.cols]))
  tgx <- read.delim(fx["targets"])
  stopifnot(all(c("I1", "adapter.dimers", "library.complexity") %in% names(tgx)),
            all(file.exists(file.path(dx, tgx$I1))), all(tgx$library.complexity > 0))
  cat("OK\n")

  section("simFASTQ passes a background file to simBulk and saves the background reads")
  bfa <- tempfile(fileext = ".fa")
  writeLines(c(">T1.1|G1.1|x|x|T1-201|g1|1500|protein_coding|", rand_seq(1500),
               ">T1.2|G1.1|x|x|T1-202|g1|1500|protein_coding|", rand_seq(1500),
               ">T2.1|G2.1|x|x|T2-201|g2|1500|protein_coding|", rand_seq(1500)), bfa)
  btp <- simTPM(data.frame(TranscriptID = c("T1.1", "T1.2", "T2.1"), GeneID = c("G1.1", "G1.1", "G2.1"),
                           Baseline = c(1, 2, 3)), group = c("A", "B"), de = list(), library.size = c(3000, 4000))
  db <- tempfile("sirat-bg-")
  set.seed(5)
  fb <- simFASTQ(btp, transcript.file = bfa, output.dir = db, background = bgf)
  stopifnot("background" %in% names(fb), file.exists(fb["background"]))
  bt <- read.delim(fb["background"])
  cb <- read.delim(fb["counts"])
  stopifnot(identical(names(bt), c("ID", "source", "Length", "A_rep1", "B_rep1")),
            identical(bt$ID, unname(names(sq))),
            all(colSums(bt[, 4:5]) + colSums(cb[, 4:5]) == c(3000, 4000)),
            all(bt$B_rep1[bt$source == "intronic"] > 0),
            !file.exists(file.path(dest, "background.tsv.gz")))       # no background, no file
  cat("OK\n")

  section("1 vs 2 threads give identical counts")
  ids2 <- make_synth_fasta(fa, n.multi = 12L, n.single = 6L)
  ctg2 <- SIRAT:::.readFasta(fa)
  set.seed(99)
  tp2 <- simTPM(data.frame(TranscriptID = ctg2$TranscriptID, GeneID = ctg2$GeneID,
                           Baseline = runif(nrow(ctg2))),
                group = rep(c("A", "B"), each = 2), de = de1, library.size = 1500)
  run_counts <- function(nthreads) {
    d <- tempfile("sirat-rep-")
    set.seed(99)
    f <- simFASTQ(tp2, transcript.file = fa, output.dir = d,
                  nthreads = nthreads)
    read.delim(f["counts"])
  }
  stopifnot(isTRUE(all.equal(run_counts(1), run_counts(2))))
  cat("OK\n")

  section("simFASTQ simulates again when a read file listed in targets is missing")
  dm <- tempfile("sirat-missing-")
  set.seed(12)
  fm <- simFASTQ(tp2, transcript.file = fa, output.dir = dm)
  r1m <- file.path(dm, read.delim(fm["targets"])$R1[1])
  stopifnot(file.remove(r1m))
  msg <- character(0)
  withCallingHandlers(simFASTQ(tp2, transcript.file = fa, output.dir = dm),
                      message = function(m) {
                        msg <<- c(msg, conditionMessage(m)); invokeRestart("muffleMessage") })
  stopifnot(file.exists(r1m), !any(grepl("already simulated", msg)))
  cat("OK\n")
}

# --- simFASTQ: finished runs, quotes in names, unsafe sample names -----------------------------
{
  section("simFASTQ recognises a finished run only for the same simulation")
  fa <- tempfile(fileext = ".fa")
  ids <- make_synth_fasta(fa, n.multi = 15L, n.single = 10L)
  ctg <- SIRAT:::.readFasta(fa)
  keep <- ctg$TranscriptID %in% ids[seq_len(50)]
  blf <- data.frame(TranscriptID = ctg$TranscriptID[keep], GeneID = ctg$GeneID[keep],
                    Baseline = runif(sum(keep)), EffectiveLength = 400)
  msgs <- function(expr) { m <- character(0); v <- withCallingHandlers(expr, message = function(e) { m <<- c(m, conditionMessage(e)); invokeRestart("muffleMessage") }); list(value = v, msg = m) }
  # a quote in a group label (and so in the sample names) must not break the finished-run check
  dq <- tempfile("sirat-quote-")
  set.seed(11)
  tq <- simTPM(blf, group = rep(c('A"x', "B"), each = 2), de = list(), library.size = 1000)
  f1 <- msgs(simFASTQ(tq, transcript.file = fa, output.dir = dq, optical.duplication.rate = 0.05))
  f2 <- msgs(simFASTQ(tq, transcript.file = fa, output.dir = dq, optical.duplication.rate = 0.05))
  stopifnot(any(grepl("already simulated", f2$msg)), !any(grepl("Simulating reads", f2$msg)),
            "noptical" %in% names(f1$value), identical(f2$value, f1$value))   # same paths, extras included
  # another simulation in the same folder is simulated again
  set.seed(12)
  tq2 <- simTPM(blf, group = rep(c('A"x', "B"), each = 2), de = list(), library.size = 1500)
  f3 <- msgs(simFASTQ(tq2, transcript.file = fa, output.dir = dq))
  stopifnot(any(grepl("another simulation", f3$msg)), any(grepl("Simulating reads", f3$msg)),
            all(colSums(read.delim(f3$value["counts"], quote = "", check.names = FALSE)[colnames(tq2$tpm)]) == 1500))
  # sample names that are not safe file names are refused before anything is written
  set.seed(13)
  ts <- simTPM(blf, group = rep(c("trt/1", "B"), each = 2), de = list(), library.size = 500)
  ds <- tempfile("sirat-slash-")
  err <- tryCatch(simFASTQ(ts, transcript.file = fa, output.dir = ds), error = function(e) conditionMessage(e))
  stopifnot(grepl("sample names become file names", err), !dir.exists(ds))
  cat("OK\n")

  section("simFASTQ refuses the simBulk arguments it sets itself")
  dc <- tempfile("sirat-dots-")
  err <- tryCatch(simFASTQ(tq, transcript.file = fa, output.dir = dc, library.size = 10), error = function(e) conditionMessage(e))
  stopifnot(grepl("sets library.size itself", err), !dir.exists(dc))
  err <- tryCatch(simFASTQ(tq, transcript.file = fa, output.dir = dc, simplify.transcript.names = FALSE, expression.levels = 1), error = function(e) conditionMessage(e))
  stopifnot(grepl("expression.levels", err), grepl("simplify.transcript.names", err), grepl("itself", err))
  cat("OK\n")

  section("a finished simFASTQ run is recognised after its folder is moved")
  dmv <- file.path(tempfile("sirat-moved-"), "new")
  dir.create(dirname(dmv))
  stopifnot(file.rename(dq, dmv))
  f4 <- msgs(simFASTQ(tq2, transcript.file = fa, output.dir = dmv))   # dq holds the run of tq2 (above)
  stopifnot(any(grepl("already simulated", f4$msg)), !any(grepl("Simulating reads", f4$msg)),
            all(dirname(f4$value) == normalizePath(dmv)))
  cat("OK\n")

  section("simFASTQ lists I1 only when the run writes it, and compares the run settings")
  # an interrupted run with UMIs in I1, retried without UMIs: the old I1 files are not listed
  di <- tempfile("sirat-i1-")
  set.seed(14)
  f5 <- msgs(simFASTQ(tq, transcript.file = fa, output.dir = di, umi.length = 8L))
  stopifnot("I1" %in% names(read.delim(f5$value["targets"])))
  file.remove(f5$value["targets"])
  f6 <- msgs(simFASTQ(tq, transcript.file = fa, output.dir = di))
  stopifnot(any(grepl("Simulating reads", f6$msg)), !"I1" %in% names(read.delim(f6$value["targets"])))
  # the same simulation with other simBulk settings is simulated again
  f7 <- msgs(simFASTQ(tq, transcript.file = fa, output.dir = di, optical.duplication.rate = 0.05))
  stopifnot(any(grepl("another simulation", f7$msg)), any(grepl("Simulating reads", f7$msg)), "noptical" %in% names(f7$value))
  # a finished run with adapter dimers is recognised (counts hold transcript reads only)
  dd <- tempfile("sirat-dimer-")
  f8 <- msgs(simFASTQ(tq, transcript.file = fa, output.dir = dd, adapter.dimer.rate = 0.05))
  f9 <- msgs(simFASTQ(tq, transcript.file = fa, output.dir = dd, adapter.dimer.rate = 0.05))
  stopifnot(any(grepl("already simulated", f9$msg)), !any(grepl("Simulating reads", f9$msg)), identical(f9$value, f8$value))
  cat("OK\n")
}

cat("\nALL TESTS PASSED\n")
