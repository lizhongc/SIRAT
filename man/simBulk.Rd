\name{simBulk}
\alias{simBulk}
\title{Generate Simulated Paired-End Reads from a Set of Transcripts}
\description{
\code{simBulk} generates simulated paired-end RNA-seq reads, in two gzipped FASTQ files (R1 and R2), from a set of transcript sequences with given expression levels.
The argument names follow \code{simReads} in the Rsubread package; the model and the engine are this package's own.
}
\usage{
simBulk(transcript.file, expression.levels, output.prefix, library.size = 1e5,
         quality.profile = "novaseqx-150", simulate.sequencing.error = TRUE,
         strandedness = 0, fragment.length = c("short", "medium", "long"),
         fragment.length.min = 20L, fragment.length.max = NULL,
         fragment.length.mean = NULL, fragment.length.sd = NULL,
         fragment.length.family = c("lognormal", "gamma"),
         degradation.rate = 0, gc.bias = NULL, duplication.rate = NULL,
         pcr.cycles = 12L, pcr.efficiency = 0.8, pcr.efficiency.sd = 0,
         pcr.error.rate = 0,
         umi.length = 0L, umi.location = c("I1", "R1", "R2", "header"), umi.spacer = "",
         optical.duplication.rate = 0, adapter.dimer.rate = 0,
         adapter = c("profile", "truseq", "nextera"), background = NULL,
         read.names = c("simple", "illumina"), illumina.header = list(),
         truth.in.read.names = FALSE, simplify.transcript.names = FALSE,
         read.order = c("chunk", "global"), molecule.table = FALSE,
         compress.level = 1L, nthreads = 1L)
}
\arguments{
  \item{transcript.file}{character string giving the name of a FASTA or gzipped FASTA file of transcript sequences. Transcript names must be unique. Lines may have any length. Bases are read in upper case, \code{U} as \code{T} and any other letter than A, C, G, T, N (IUPAC codes) as \code{N}; characters that are not letters, such as gaps, are dropped.}
  \item{expression.levels}{numeric vector of relative expression levels, one per transcript in the order of \code{transcript.file}, or named by the transcript names of \code{transcript.file} in any order (the file is then read once more to match them). Missing values are set to zero; negative values are not allowed and at least one value must be positive. These are the expression levels of one sample, including its biological variation: \code{simBulk} adds only technical variation, so replicates should be simulated from different expression vectors.}
  \item{output.prefix}{character string giving the directory and the start of the names of the output files: \code{<output.prefix>_R1.fastq.gz} and \code{<output.prefix>_R2.fastq.gz}, and \code{<output.prefix>_I1.fastq.gz} for UMIs in an index read and \code{<output.prefix>_molecules.tsv.gz} for the molecule table. For example, \code{"sim/sample1"} writes \code{sim/sample1_R1.fastq.gz}. The directory must exist; existing files are overwritten. The files are written as \code{<name>.<pid>.part} (\code{<pid>}: the process id) and renamed one by one when the run is complete, so a run that fails or is interrupted leaves earlier files of the same names unchanged; only a failure of the renaming itself (for example a file locked by another program) can leave some files replaced and others not. Do not run two simulations with the same output names at the same time.}
  \item{library.size}{number of read pairs (fragments) to generate, at most 999,999,999.}
  \item{quality.profile}{a built-in quality profile, \code{"novaseqx-150"} (NovaSeq X, 2 x 150 bp, TruSeq adapter, the default), \code{"novaseqx-150-nextera"} (NovaSeq X, 2 x 150 bp, Nextera adapter), \code{"novaseqx-100"} (NovaSeq X, 2 x 100 bp, TruSeq adapter), \code{"novaseq6000-100"} (NovaSeq 6000, 2 x 100 bp, TruSeq adapter), \code{"nextseq2000-66"} (NextSeq 1000/2000, 2 x 66 bp, TruSeq adapter) or \code{"nextseq500-81"} (NextSeq 500, 2 x 81 bp, TruSeq adapter), or a profile object from \code{\link{getQualityProfile}} or \code{\link{estimateQualityProfile}}; the droplet profiles of \code{\link{simCells}} are not accepted. The profile fixes the read length and, unless \code{adapter} replaces it, the adapter. See Details.}
  \item{simulate.sequencing.error}{logical; if \code{TRUE}, quality strings and substitution errors are simulated from \code{quality.profile}; if \code{FALSE}, reads have no errors and every quality is \code{H}.}
  \item{strandedness}{a number \eqn{s} in \eqn{[-1, 1]}: R1 comes from the transcript (sense) strand with probability \eqn{(1 + s)/2} and from the opposite strand otherwise, so \code{1} is a stranded library with R1 sense (featureCounts \code{strandSpecific = 1}, Salmon \code{ISF}), \code{-1} an inversely stranded library such as dUTP (featureCounts 2, Salmon \code{ISR}), and \code{0} an unstranded library. Values in between give a fraction \eqn{(1 - |s|)/2} of read pairs in the wrong orientation. R2 always comes from the strand opposite to R1. See Details for library molecules.}
  \item{fragment.length}{preset of the fragment-length distribution: \code{"short"} (the default; mean 180, standard deviation 70, at most 500), \code{"medium"} (250, 85, at most 1000) or \code{"long"} (300, 105, at most 1000). See Details.}
  \item{fragment.length.min}{minimum fragment length, at least 1. Fragments shorter than the reads give reads that run into the adapter (see Details).}
  \item{fragment.length.max}{maximum fragment length. \code{NULL} (the default) takes the maximum of the \code{fragment.length} preset.}
  \item{fragment.length.mean}{mean of the simulated fragment lengths. The parameters of the log-normal or gamma distribution are solved numerically so that the discretised and truncated distribution on [\code{fragment.length.min}, \code{fragment.length.max}] has mean \code{fragment.length.mean} and standard deviation \code{fragment.length.sd}, as measured in real data. These are the moments of the simulated lengths when the transcripts are longer than \code{fragment.length.max}; fragments of shorter transcripts are redrawn below their transcript length (see Details), which lowers the mean of the library slightly. An error reports the closest achievable values if no distribution of the chosen family on [\code{fragment.length.min}, \code{fragment.length.max}] has these moments. \code{NULL} (the default) takes the mean of the \code{fragment.length} preset.}
  \item{fragment.length.sd}{standard deviation of the simulated fragment lengths, in the same sense as \code{fragment.length.mean}. \code{NULL} (the default) takes the standard deviation of the \code{fragment.length} preset.}
  \item{fragment.length.family}{shape of the fragment-length distribution: \code{"lognormal"} (the default) or \code{"gamma"}. In six human paired-end libraries the log-normal fitted the observed lengths clearly better than the gamma.}
  \item{degradation.rate}{RNA degradation rate \eqn{\delta} per kb (0, the default, means none). A fragment whose start is \eqn{d} bases from the 3' end of its transcript is kept with weight \eqn{e^{-\delta d/1000}}, so coverage rises towards the 3' end. Six human poly(A) libraries with good RNA gave about 0.04 to 0.06; degraded RNA has larger values. At most 100, and \code{degradation.rate * fragment.length.min} at most 700000 (otherwise even the shortest fragments are kept with weight below \eqn{e^{-700}}).}
  \item{gc.bias}{\code{NULL} (the default, no GC bias), a preset, \code{"mild"} or \code{"strong"}, or 21 positive weights for fragments with GC content 0, 0.05, ..., 1, interpolated linearly in between; only their ratios matter. See Details.}
  \item{duplication.rate}{expected fraction of read pairs that are duplicates, \eqn{1 - D/N} with \eqn{D} the number of distinct molecules read. The library complexity (number of unique molecules before PCR) that gives this rate under the PCR settings is computed, PCR amplification is simulated and the \code{library.size} read pairs are drawn from the amplified molecules, so molecules can be read more than once. If not given (the default), every read pair comes from its own molecule.}
  \item{pcr.cycles}{number of PCR cycles (0 to 30). Like \code{pcr.efficiency}, \code{pcr.efficiency.sd} and \code{pcr.error.rate}, it is used only with \code{duplication.rate}: without it there is no PCR.}
  \item{pcr.efficiency}{probability that a copy is duplicated in a PCR cycle; the mean efficiency if \code{pcr.efficiency.sd > 0}.}
  \item{pcr.efficiency.sd}{standard deviation of the PCR efficiency between molecules; if positive, each molecule's efficiency is drawn from a Beta distribution with this mean and standard deviation.}
  \item{pcr.error.rate}{probability that a base is substituted when a copy is made in PCR; errors are inherited by later copies, in the fragment and in the UMI.}
  \item{umi.length}{length of the unique molecular identifier (0 to 32); 0 means no UMI. Each molecule gets a random UMI before PCR, so its duplicates share it.}
  \item{umi.location}{where the UMI is written: \code{"I1"}, a separate index read file \code{<output.prefix>_I1.fastq.gz}; \code{"R1"} or \code{"R2"}, inline at the start of that read, followed by \code{umi.spacer} and then the insert, so the read length stays that of the profile; \code{"header"}, appended to the read name as \code{_<UMI>}, the format written by \code{umi_tools extract}. UMIs in the index read and the header carry sequencing errors drawn like those of the reads.}
  \item{umi.spacer}{bases (A, C, G, T, N) written after an inline UMI.}
  \item{optical.duplication.rate}{expected fraction of read pairs that are optical duplicates (0 to 0.5; default 0). Each read pair is, with this probability, a copy of the cluster just before it, written in the neighbouring well; see Details.}
  \item{adapter.dimer.rate}{fraction of read pairs that are adapter dimers, with no insert (0 to 0.5; default 0). Five NovaSeq X libraries had 0.008 to 0.027.}
  \item{adapter}{the adapter of the read-through of short inserts and of adapter dimers: \code{"profile"} (the default), the adapter of \code{quality.profile}; \code{"truseq"} or \code{"nextera"} replaces it, for any profile.}
  \item{background}{\code{NULL} (the default: reads from the transcripts only), or the path of a background FASTA file (plain or gzipped) from which a part of the read pairs is drawn: intronic, intergenic and rRNA fragments, with the shares given in the file (see Details). \code{\link{backgroundSequences}()} builds such a file from a genome and a GTF.}
  \item{read.names}{\code{"simple"} (the default) for names \code{R<number>}, or \code{"illumina"} for Illumina (Casava 1.8) names with lane, tile and well coordinates; see Details.}
  \item{illumina.header}{list of settings for Illumina names, with any of \code{instrument} (default \code{"SIRAT"}), \code{run} (1), \code{flowcell} (\code{"FC00001"}), \code{index} (\code{"1"}; the sample index written in the comment, e.g. \code{"ACGTACGT+TTGCAAGC"}) and \code{lanes} (1, at most 8).}
  \item{truth.in.read.names}{logical; if \code{TRUE}, the true transcript and position of each read are written into its name.}
  \item{simplify.transcript.names}{logical; if \code{TRUE}, transcript names are cut at the first space, tab or \code{|}. Trailing spaces and tabs are always removed from names.}
  \item{read.order}{\code{"chunk"} (default) shuffles the read pairs within chunks of about 16384 read pairs, which is fast but keeps the duplicates of a molecule close together in the files; \code{"global"} shuffles all read pairs through temporary files in \code{tempdir()}, so that any part of the files is a random subsample; its memory use does not grow with the library size, but it takes longer and needs temporary disk space about the size of the uncompressed reads. \code{"global"} always simulates library molecules (see Details), so it gives the same read pairs as \code{"chunk"} when molecules are simulated anyway; otherwise its read pairs follow the same distribution but are not the same.}
  \item{molecule.table}{logical; if \code{TRUE}, writes \code{<output.prefix>_molecules.tsv.gz} with one row per molecule (see Value).}
  \item{compress.level}{gzip compression level from 0 (no compression) to 9. Level 1 (the default) is several times faster than the usual gzip level 6 and gives slightly larger files; most of the run time is compression.}
  \item{nthreads}{number of threads, reduced to the number of processors and to the OpenMP thread limit (environment variable \code{OMP_THREAD_LIMIT}) when larger. Without OpenMP, one thread is used. The output does not depend on \code{nthreads}.}
}
\details{
The method is described in detail in the accompanying report. For each fragment, independently:
\itemize{
  \item a transcript is drawn with probability proportional to \eqn{e_i \tilde L_i}, where \eqn{e_i} is the expression level and \eqn{\tilde L_i = L_i - E(F \mid F \le \min(L_i, M)) + 1} is the effective length: the transcript length minus the mean length of the fragments that fit in it, plus 1, as in RSEM, kallisto and Salmon. Counts divided by \eqn{\tilde L_i} therefore estimate the expression levels. The fragment counts are multinomial, and transcripts shorter than \eqn{m} = \code{fragment.length.min} get no reads;
  \item the fragment length is drawn from a log-normal (default) or gamma distribution with the given mean and standard deviation, discretised and truncated to [\code{fragment.length.min}, \code{fragment.length.max}]; a fragment longer than its transcript is redrawn from the distribution truncated at the transcript length. Real libraries are often more right-skewed than a gamma distribution with the same mean and standard deviation can be, and somewhat more than a log-normal, which is therefore the default;
  \item the start position is uniform on \eqn{1, \dots, L - F + 1}, so every position of the transcript can start or end a fragment with the same probability;
  \item R1 and R2 are taken from the two ends of the fragment, in opposite orientations; reverse-strand reads are reverse complemented;
  \item with sequencing errors, each read gets a quality string from the quality profile, and bases are replaced with the error probability of their cycle and quality (see below).
}

Fragment length is a property of the library preparation, not of the sequencer, so it is set apart from the quality profile. The presets of \code{fragment.length} come from the fragment-length distributions that Salmon estimated from adapter-trimmed reads of ten RNA-seq datasets (human and mouse; NextSeq 500, NextSeq 2000, NovaSeq 6000 and NovaSeq X), whose library means fall into three groups: \code{"short"} (means 176 to 208 in four datasets; about 40\% of the inserts shorter than 150 bp), \code{"medium"} (239 to 267, three datasets) and \code{"long"} (290 to 304, three datasets, with a few percent of fragments longer than 500). A given \code{fragment.length.mean}, \code{fragment.length.sd} or \code{fragment.length.max} replaces only its own part of the preset.

Fragments are drawn independently, so the reads are in random order and the first reads of a file are a random subsample.

Random numbers come from the xoshiro256** generator (Blackman and Vigna), seeded from R's random number stream, so \code{set.seed} makes the output reproducible.
Fragments are processed in chunks of 16384; chunk \eqn{c} uses its own stream (the seeded state advanced by \eqn{c} jumps of \eqn{2^{128}} steps).
Chunks are simulated and compressed in parallel with OpenMP and written in order, each as a separate gzip member; files made of several gzip members are valid gzip files.
For the same seed, the files and the counts are identical for any \code{nthreads}.

\emph{Quality strings and sequencing errors.}
Quality strings come from a quality profile: each read pair belongs to a class of clusters of similar quality, drawn from the class frequencies, and within the class the quality values along R1 and along R2 follow first-order Markov chains, with a distribution for the first cycle and a transition matrix for each later cycle.
The shared class makes good and poor clusters persist along a read and between mates, as in real data.
Each base is then substituted with the error probability of its quality value and cycle; for the built-in profiles these probabilities were calibrated against the genome rather than taken from the nominal \eqn{10^{-Q/10}}, and the new base comes from a substitution matrix per mate.
A UMI read uses the R1 chain of the read pair's class.
The built-in profiles were estimated from public read pairs, equally from each source: \code{"novaseqx-150"} from six human whole-blood poly-A RNA-seq libraries of three NovaSeq X runs (BioProject PRJNA1463078; quality values Q2, 12, 24, 40), \code{"novaseqx-150-nextera"} from six human Nextera RNA-seq libraries of one NovaSeq X run (BioProject PRJNA1142858; the same quality values), \code{"novaseqx-100"} from six human RNA-seq libraries of two NovaSeq X runs and \code{"novaseq6000-100"} from six libraries of three NovaSeq 6000 runs of the same study, BioProject PRJNA1391459 (Q2, 12, 24, 40 and Q2, 11, 25, 37), \code{"nextseq2000-66"} from six mouse RNA-seq libraries of two NextSeq 2000 runs (BioProjects PRJNA1211682 and PRJNA1016038; Q2, 12, 26, 34, the standard NextSeq 2000 quality table) and \code{"nextseq500-81"} from six human NextSeq 500 libraries of GEO series GSE172421 (Q2, 14, 21, 27, 32, 36).
Their error rates were measured on reads aligned to the genome (GRCh38 or GRCm39) at positions that are not variants, and corrected for the errors that alignment hides (by simulating, aligning and measuring again); high-quality values err two to five times more often than their nominal rate.

\emph{Coverage bias.}
With \code{degradation.rate} or \code{gc.bias}, the start of a fragment of length \eqn{f} is drawn with probability proportional to \eqn{w(s, f) = e^{-\delta d}\,w_{GC}}, where \eqn{d} is the distance from the start to the 3' end and \eqn{w_{GC}} the weight of the fragment's GC content; the fragment length keeps its distribution. The presets of \code{gc.bias} were measured on 30 public libraries (six per dataset) as the ratio of observed fragments to those expected under uniform starts, from uniquely mapped fragments on single-isoform protein-coding transcripts: \code{"mild"}, the median of four datasets (blood and Nextera NovaSeq X, mouse NextSeq 2000, brain NovaSeq 6000), is nearly flat between GC 0.35 and 0.7 (weights 0.81 to 1) and falls to 0.47 at low and 0.61 at high GC; \code{"strong"}, from brain libraries on the NovaSeq X, peaks at GC 0.5 and falls to 0.25 at GC 0.3 and 0.41 at 0.7. The same study on the NovaSeq 6000 gave a mild curve, so GC bias belongs to the library, not to the quality profile.
Transcripts are then chosen in proportion to the expression level times the effective length \eqn{\sum_f g(f \mid f \le L) \sum_s w(s, f)}, which equals the usual effective length without bias. Degradation therefore gives long transcripts fewer reads per base.
Degradation starts are drawn exactly; the GC weight is applied by rejection. With GC weights, the effective length is computed exactly at one fragment length per block of ten and scaled within the block.
Both options apply to library molecules as well. The 3' bias they produce is a smooth function of position; a drop in coverage along long 3' UTRs, from shorter 3' UTRs being used than annotated, should be simulated through the transcript sequences instead.

\emph{Library molecules, PCR and UMIs.}
If \code{duplication.rate}, a UMI, the molecule table or the global read order is requested, the library is simulated molecule by molecule.
\eqn{C} molecules are drawn as above; each gets a UMI; in each of the \code{pcr.cycles} cycles, every copy of molecule \eqn{j} is duplicated with probability \eqn{\eta_j}, and each base of a new copy is substituted with probability \code{pcr.error.rate}.
The \code{library.size} read pairs are then drawn from all copies, so molecule \eqn{j} is read in proportion to its number of copies.
With \code{strandedness} \eqn{s}, a molecule is strand-marked with probability \eqn{|s|}, and then all its read pairs have R1 sense (\eqn{s > 0}) or antisense (\eqn{s < 0}), as in an intact stranded library; otherwise each of its read pairs gets its own random orientation, as when both strands of a fragment are amplified. Each read pair is still sense with probability \eqn{(1 + s)/2}.
Each read pair gets its own quality strings and sequencing errors.
The expected number of copies is \eqn{(1+\eta)^c}, and the expected duplication rate is \eqn{1 - E(D)/N} with \eqn{E(D) = \sum_j \{1 - (1 - x_j)^N\}}, \eqn{x_j} the share of copies of molecule \eqn{j}; it is about \eqn{N/(2C)} when \eqn{N} is much smaller than \eqn{C}, and larger when the efficiency varies.
The output does not depend on \code{nthreads}.

Read names are \code{R} followed by a 9-digit read number starting from 0.
With \code{truth.in.read.names = TRUE} they are followed by the transcript name, the 1-based leftmost positions of the insert parts of R1 and R2 and the fragment length, separated by colons; when molecules are simulated, \code{:m} and the molecule number follow. For an inline UMI the positions are those of the insert part of the read. Adapter dimers have the transcript name \code{dimer} and fragment length 0.
With \code{read.names = "illumina"}, they have the Illumina form \code{@<instrument>:<run>:<flowcell>:<lane>:<tile>:<x>:<y> <read>:N:0:<index>}, with read 1, 2 and 3 for R1, R2 and I1.
The coordinates are a one-to-one function of the position of the read pair in the files, so names are unique: read pairs fill the lanes in order, in parts that differ by at most one read pair, each lane uses up to 624 tiles (numbered 1101 to 2478, as on a NovaSeq flow cell) with at most 1000 read pairs per tile (more when all 624 are used), and each tile fills a hexagonal grid of wells row by row, with x in about 1000-32000 and y in about 1000-37000.
The order of molecules in the files is still random, so a molecule's position on the flow cell is random.
The truth requested by \code{truth.in.read.names} is then written after the comment, as \code{tx=<transcript>;p1=<R1 position>;p2=<R2 position>;f=<fragment length>} and \code{;m=<molecule>}, so that tools such as Picard can still read the tile and coordinates from the name; a UMI with \code{umi.location = "header"} is appended to the name as \code{_<UMI>}, as by \code{umi_tools extract}.

\emph{Short inserts and adapters.}
A fragment shorter than the read fills only the start of each read: R1 and R2 hold the \eqn{F} bases from their ends of the fragment, as for longer fragments, and then read on into the adapter.
The adapter is the \code{adapter} element of the quality profile, or the one given by the argument \code{adapter}: \code{"nextera"} (tagmentation libraries), \code{"truseq"} (ligation libraries), or, in a profile object, a list of two read-through templates \code{r1} and \code{r2} with the placeholders \code{\{i7\}} and \code{\{i5\}} for the indexes.
The read-through is the adapter, the index, and the following adapter bases, then G, which two-colour instruments report when there is no signal.
For \code{"nextera"} it is \code{CTGTCTCTTATACACATCTCCGAGCCCACGAGAC}, i7 and \code{ATCT} in R1, and \code{CTGTCTCTTATACACATCTGACGCTGCCGACGA}, i5, \code{GTGTAGATCTCGGTGGTCGCCGTATCATT} and \code{AAAAA} in R2, as observed in NovaSeq X reads; for \code{"truseq"} it is \code{AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC}, i7 and \code{ATCTCGTATGCCGTCTTCTGCTTG} in R1, and \code{AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT}, then i5 and \code{GTGT} when there is an i5, and \code{AGATCTCGGTGGTCGCCGTATCATT} in R2.
The indexes are those of \code{illumina.header$index} when it is given as sequences (\code{"<i7>"} or \code{"<i7>+<i5>"}), otherwise example indexes.
With an inline UMI, the UMI and spacer come first, then the insert part and the read-through.
An adapter dimer has no insert: both reads are read-through. Dimers belong to no transcript and are counted in the attribute \code{"adapter.dimers"} of the result; with library molecules they replace reads of molecules, like optical copies.
Adapter and poly-G bases get qualities and errors from the quality profile like any other base.

\emph{Optical duplicates.}
On patterned flow cells a template can also seed a neighbouring well, and the sequencer reports the copy as a separate cluster.
With \code{optical.duplication.rate} \eqn{\omega > 0}, each read pair after the first of a chunk is, with probability \eqn{\omega}, such a copy of the read pair just before it: the same fragment (or molecule and PCR sequence type) in the same orientation, and for an adapter dimer the same UMI, with its own quality strings and sequencing errors.
A copy replaces the read pair that would have been drawn for its position, so \code{library.size} stays the number of clusters, and the number of copies of a source cluster is geometric with mean \eqn{\omega/(1-\omega)}.
Copies are written right after their source in both read orders, so with \code{read.names = "illumina"} they lie in the neighbouring well of the same tile (wells are filled in snake order), well within the distance used by Picard MarkDuplicates for patterned flow cells; only copies that cross a tile or lane boundary do not.
With \code{truth.in.read.names}, copies are marked by \code{;opt=1} in the comment of Illumina names.

\emph{Background reads.}
Real libraries also hold reads from outside the mature transcripts: intronic reads from unspliced pre-mRNA, intergenic reads from genomic DNA and unannotated transcription, and rRNA reads. They are off by default; with \code{background}, they are drawn from a background FASTA file whose first line gives their shares of \code{library.size}, and whose records are named by their source:
\preformatted{>#shares intronic=0.05 intergenic=0.002 rRNA=0.004
>intronic.ENSG00000186529.15 CYP4F3 chr19:15640795-15662825:+ ENST00000221307.13,ENST00000585846.5
>intergenic.chr19.15662826 chr19:15662826-15712825
>rRNA.U13369.1 RNA45S U13369.1:1-13314:+}
Each record is the sequence of its source: the pre-mRNA (gene span) of a gene, a segment between genes, an rRNA.
The shares must be at least 0 and add up to less than 1; the transcripts give the remaining read pairs, so \code{expression.levels} keep their meaning for them.
Within a source, a record is drawn in proportion to its weight times its effective length: an intronic record weighs the summed expression of the transcripts listed as the last word of its header (matched to the first field of the transcript names, versions ignored), so that a gene that is not expressed gives no intronic reads; intergenic and rRNA records weigh 1.
Intronic and rRNA fragments follow \code{strandedness}, as RNA does; intergenic fragments take either strand with equal probability, as DNA does.
Everything else (fragment lengths, short inserts and adapters, coverage bias, qualities and errors, library molecules, PCR, UMIs, optical copies, read names and order) is as for the transcripts.
With \code{truth.in.read.names}, the transcript field of a background read is the record name (the first word of its header), and the positions are on the record.
The shares are of the read pairs drawn from each source; after alignment, about 56\% of the intronic pairs are counted as intronic (the others touch an exon).
In 30 public libraries, the source shares were 5 to 18\% intronic, 0 to 1\% intergenic and 0.5 to 4.4\% 45S rRNA in poly(A) libraries, and up to 78\% intronic in rRNA-depleted total-RNA libraries; intronic reads were 87 to 98\% sense in stranded libraries, and intergenic reads took both strands equally.
The defaults of \code{\link{backgroundSequences}()} (5.6\% in all) add realistic noise rather than reproduce a library: Salmon maps about 95\% of such a library.
}
\value{
Writes \code{<output.prefix>_R1.fastq.gz} and \code{<output.prefix>_R2.fastq.gz}.
Returns a data frame with columns \code{TranscriptID}, \code{Length} and \code{NReads}, the number of read pairs simulated from each transcript, and, when \code{degradation.rate} or \code{gc.bias} is used, \code{EffectiveLength}, the bias-weighted effective length, and, when \code{optical.duplication.rate > 0}, \code{NOptical}, the number of read pairs that are optical copies (an optical copy of an adapter dimer is counted as a dimer). The attribute \code{"adapter.dimers"} gives the number of adapter-dimer read pairs.
When molecules are simulated, it also has \code{NMolecules}, the number of molecules of each transcript in the library, and \code{NObserved}, the number of them read at least once, and the attribute \code{"library.complexity"}, the number of molecules \eqn{C} in the library (\code{library.size} when \code{duplication.rate} is not given).
With \code{umi.location = "I1"}, \code{<output.prefix>_I1.fastq.gz} holds the UMI reads.
With \code{molecule.table = TRUE}, \code{<output.prefix>_molecules.tsv.gz} has the columns \code{molecule}, \code{transcript}, \code{start}, \code{length}, \code{strand} (\code{+} or \code{-} for a strand-marked molecule whose R1 is always sense or antisense, \code{.} for an unmarked molecule), \code{umi}, \code{efficiency}, \code{copies} (after PCR), \code{types} (sequence variants created by PCR errors) and \code{reads}, and, with optical duplicates, \code{optical} (how many of the reads are optical copies).
With \code{background}, the attribute \code{"background"} is a data frame with one row per background record: \code{ID}, \code{source}, \code{Length}, \code{NReads} and, as for the transcripts, \code{NOptical}, \code{NMolecules} and \code{NObserved}.
The FASTA file is read once, or twice when \code{expression.levels} is named (the background file twice: its headers, then its sequences).
}
\references{
Blackman D, Vigna S. xoshiro256** 1.0. \url{https://prng.di.unimi.it/}.
}
\author{Lizhong Chen}
\seealso{\code{\link{scanFasta}}}
\examples{
fa <- system.file("extdata", "toy-transcripts.fa", package = "SIRAT")
prefix <- file.path(tempdir(), "toy")
set.seed(1)
counts <- simBulk(fa, c(1, 2, 1), prefix, library.size = 1000,
                   truth.in.read.names = TRUE, nthreads = 2)
counts
readLines(paste0(prefix, "_R1.fastq.gz"), n = 4)

# mild degradation and a GC curve close to that of six human libraries
gc <- c(rep(0.94, 8), 1, 1, 1, 1, 0.99, 0.97, 0.9, rep(0.9, 6))
set.seed(1)
simBulk(fa, c(1, 2, 1), prefix, library.size = 1000, degradation.rate = 0.05,
         gc.bias = gc)
}
