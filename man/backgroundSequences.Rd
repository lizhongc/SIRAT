% Hand-maintained documentation (SIRAT does not use roxygen2).
\name{backgroundSequences}
\alias{backgroundSequences}
\title{Build the background sequences for intronic, intergenic and rRNA reads}
\usage{
backgroundSequences(
  genome.file,
  output.file,
  assembly = c("hg38", "mm39"),
  release = NULL,
  intronic = 0.05,
  intergenic = 0.002,
  rRNA = 0.004,
  gene.types = "protein_coding",
  segments = 2000L,
  segment.length = 50000L,
  cache = tools::R_user_dir("SIRAT", "cache")
)
}
\arguments{
\item{genome.file}{Genome FASTA, plain or gzipped (e.g. GENCODE's
\code{GRCh38.primary_assembly.genome.fa.gz}). It is read one sequence at a time.}

\item{output.file}{The \code{.fa.gz} file to write.}

\item{assembly}{\code{"hg38"} or \code{"mm39"}: the GENCODE annotation and the 45S
unit.}

\item{release}{GENCODE release of the annotation (e.g. \code{"50"} or \code{"M39"}),
downloaded to \code{cache} on first use. It should be the release of the transcriptome
given to \code{simBulk()}, whose transcripts the intronic records list.}

\item{intronic, intergenic, rRNA}{Shares of \code{library.size} drawn from the three
sources, each \eqn{\ge 0} and adding up to less than 1. They are written in the first
line of the file; another mix needs another file.}

\item{gene.types}{GENCODE gene types whose gene spans make the intronic records.}

\item{segments, segment.length}{Number and length of the intergenic segments.}

\item{cache}{Directory of the downloaded annotation and 45S unit.}
}
\value{
\code{output.file}, invisibly.
}
\description{
Writes the background file that \code{\link[=simBulk]{simBulk(background = )}}
draws intronic, intergenic and rRNA read pairs from, as shares of the library, next to
the transcript reads. The file depends on the genome, the annotation and the shares,
not on the expression, so it is built once and reused.
}
\details{
The first line gives the shares,
\code{>#shares intronic=0.05 intergenic=0.002 rRNA=0.004}. The records are:
\describe{
\item{intronic}{the gene span (pre-mRNA) of every gene of \code{gene.types}, on the
gene's strand, named \code{intronic.<gene_id>}, with the gene name, location and the
comma-separated transcripts of the gene in the header. \code{simBulk()} gives a gene
intronic reads in proportion to the summed expression of these transcripts times the
length of the span.}
\item{intergenic}{\code{segments} segments of \code{segment.length} bases, evenly spaced
over the gaps between genes (of any type) of the primary chromosomes (\code{chr1},
\code{chr2}, \ldots, \code{chrX}, \code{chrY}), on the forward strand, named
\code{intergenic.<chr>.<start>}. Segments with an \code{N} (or another non-ACGT letter)
are dropped, so the file can hold fewer. They model genomic DNA: \code{simBulk()} draws
their fragments from both strands, in proportion to length.}
\item{rRNA}{the 45S pre-rRNA unit (18S, 5.8S, 28S and spacers), which no
transcriptome holds and the primary assemblies hold only as partial copies: GenBank
U13369.1:1-13314 (human) or BK000964.3:1-13403 (mouse), fetched from NCBI once. The
other rRNAs (5S, 5.8S, the mitochondrial 12S and 16S) are transcripts of the GENCODE
transcriptome, so their reads come with the expression levels.}
}
The genome sequences are converted to upper case (soft masking removed).

The shares are of the read pairs drawn from each source, not of the fragments a
classification of aligned reads finds: about 56\% of the intronic pairs are counted as
intronic after alignment (the others touch an exon), and transcript reads alone put
about 0.7\% of the pairs outside annotated genes.

The defaults add some realistic noise rather than reproduce a library: they keep the mix
of the median source shares of 30 public libraries (intronic 0.13, intergenic 0.005,
45S 0.010; human blood, Nextera and brain, mouse NextSeq) and scale it to about 5.6\%
of the read pairs, of which Salmon (with the genome as decoys) maps about 95\%. The
public libraries ranged from 5 to 18\% intronic, 0 to 1\% intergenic and 0.5 to 4.4\%
45S in poly(A) libraries, and 15 to 78\% intronic in ribosome-depleted brain libraries.

For GRCh38 and GENCODE v50 the file holds 1.42 Gb of intronic sequence (20,107 genes;
all genes would be about 2.5 Gb), 77 Mb intergenic (1,539 segments; 461 of the 2,000
contained an N) and the 13 kb 45S unit: 422 MB, built in about 6 minutes with a peak of
3.5 GB of memory.
}
\examples{
\dontrun{
backgroundSequences("GRCh38.primary_assembly.genome.fa.gz", "background-v50.fa.gz",
                    assembly = "hg38", release = "50")
simBulk("gencode.v50.transcripts.fa.gz", tpm, "sample1",
               background = "background-v50.fa.gz")
}
}
\seealso{
\code{\link[=simFASTQ]{simFASTQ()}}, \code{\link[=simBulk]{simBulk()}}
}
