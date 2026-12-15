\name{simAbundance}
\alias{simAbundance}
\title{Abundance Matrix for a Group Design with Batch Effects}
\description{
Builds the matrix of expected proportions \eqn{a_{gi} \propto p_g 2^{\beta_{g,c(i)} + \gamma_{g,b(i)}}}, with every
column rescaled to sum to 1, from Good-Turing baseline proportions \eqn{p_g}, log2 fold changes \eqn{\beta}
drawn relative to the first group and, if \code{batch} is given, log2 batch effects \eqn{\gamma} drawn relative to
the first batch, both centred over the levels by default (\code{effects}). Group and batch effects add on the log2 scale, so the fold changes between groups are the same in every
batch. The result is the main input of \code{\link{simCounts}}.
}
\usage{
simAbundance(group, ngenes = NULL, baseline = NULL,
  de = list(prop = 0.1, lfc = 2, dist = "null"), batch = NULL,
  be = list(prop = 0.2, lfc = 1, dist = "normal"), effects = c("centred", "reference"))
}
\arguments{
\item{group}{factor or vector of group labels, one per sample; unused factor levels are dropped (also for \code{batch}).}
\item{ngenes}{number of genes \eqn{G}; \code{NULL} (default) uses the number of reference genes of \code{baseline} (34794 for H1975, 34544 for basal, 19785 for kidney, 34154 for soleus, the \code{G} element of a quantile list). Expected counts are \eqn{p_g N_i} with \eqn{\sum_g p_g = 1}, so a smaller \code{ngenes} than the reference raises every gene's expected count by about the ratio of the two and gives fewer zeros than the reference data.}
\item{baseline}{\code{NULL} or \code{"basal"} (default: built-in Good-Turing quantiles of three sorted mouse mammary basal-cell libraries of GSE227748, salmon against GENCODE vM39 summarized to genes, all 34544 genes with a non-zero count), \code{"H1975"} (three H1975 lung adenocarcinoma cell-line libraries of GSE172421, salmon against GENCODE v50 summarized to genes, all 34794 genes with a non-zero count), \code{"kidney"} (70 TCGA kidney normal samples of the SimSeq package, all 19785 genes with a non-zero count), \code{"soleus"} (eight soleus libraries of GSE338580 from 28-month-old male C57BL/6 control mice, one per animal, salmon against GENCODE vM39 summarized to genes, all 34154 genes with a non-zero count; a muscle profile in which the 100 most abundant genes, many of them mitochondrial, take about half of the reads), \code{list(qgrid, qprop, G)}: the quantile function of pooled Good-Turing proportions of reference libraries, \code{qprop} at probabilities \code{qgrid} in [0, 1], with \code{G} the number of reference genes; or numeric proportions of length \code{G}.}
\item{de}{\code{list(prop, lfc, dist)}, or a \code{G x nlevels(group)} matrix of log2 fold changes. Each group after the first is compared with the first: \code{round(prop * G)} genes, chosen at random and independently for each group, get a log2 fold change drawn by \code{dist}: \code{"null"}, \code{+lfc} or \code{-lfc} with equal probability; \code{"uniform"}, uniform on \code{(-lfc, lfc)}; \code{"normal"}, normal with mean 0 and standard deviation \code{lfc} (\code{lfc} positive); \code{prop} and \code{lfc} may each have one value per group after the first, named by group level (in any order) or in level order, while \code{dist} is one family used for every group, e.g. \code{de = list(prop = c(B = 0.1, C = 0.05), lfc = c(B = 1, C = 2))}.}
\item{batch}{factor or vector of batch labels, one per sample, or \code{NULL} for no batch effect. It may be balanced with, partly confounded with or identical to \code{group}.}
\item{effects}{\code{"centred"} (default): each gene's effects are centred on the midpoint of their range across levels, (max + min)/2 (for two groups \eqn{-\beta/2} and \eqn{+\beta/2}; for a gene DE in one of three groups \eqn{-\beta/2}, \eqn{+\beta/2}, \eqn{-\beta/2}), so up- and down-regulated genes have the same average abundance and the composition effect is near zero. \code{"reference"}: the first group (and batch) is at the baseline and the effects are put on the other levels, as in the published voom design, so an up-regulated gene has a higher average abundance than a down-regulated one; with sparse counts this makes \code{filterByExpr} keep mostly up-regulated DE genes. Contrasts between levels are the same under both; a user matrix in \code{de} or \code{be} is centred too under \code{"centred"}. The stored \code{lfc} and \code{blfc} are the effects as applied.}
\item{be}{batch effects: \code{list(prop, lfc, dist)} drawn as for \code{de} with each batch after the first compared with the first, or a \code{G x nlevels(batch)} matrix of log2 effects; as for \code{de}, the list values may be given per batch after the first. The default shifts 20\% of the genes by \eqn{N(0, 1)} per batch.}
}
\value{
A list of class \code{"simAbundance"}: \code{abundance} (G x n, columns sum to 1), \code{group}, \code{lfc}
(G x groups), \code{batch} and \code{blfc} (G x batches; both \code{NULL} without batch), \code{baseline}, \code{lfcVsFirst} (G x (groups - 1): the log2 fold change of each later group against the first, as drawn, so not affected by centring), \code{deVsFirst} (\code{lfcVsFirst != 0}, the truth for each comparison with the first group) and
\code{size}, the normalizing totals \eqn{S_i = \sum_g p_g 2^{\beta_{g,c(i)} + \gamma_{g,b(i)}}} used by
\code{simCounts(composition = "fixnull")}.
}
\examples{
a <- simAbundance(rep(c("A", "B"), each = 3), ngenes = 1000)
colSums(a$abundance)
# two batches balanced over the groups
a <- simAbundance(rep(c("A", "B"), each = 4), ngenes = 1000, batch = rep(c("b1", "b2"), 4))
# batch confounded with group
a <- simAbundance(rep(c("A", "B"), each = 4), ngenes = 1000, batch = rep(c("b1", "b2"), each = 4))
# three groups, each compared with A under its own settings
a <- simAbundance(rep(c("A", "B", "C"), each = 3), ngenes = 1000,
  de = list(prop = c(B = 0.1, C = 0.05), lfc = c(B = 1, C = 2), dist = "null"))
colSums(a$deVsFirst)        # DE genes in B vs A and in C vs A
head(a$lfcVsFirst[rowSums(a$deVsFirst) > 0, ])   # log2 fold changes against A of DE genes
}
