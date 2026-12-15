/*
 * R_exports.c -- the .Call entry points of SIRAT (registered in init.c) and their small SEXP
 * helpers.
 *
 * Place in the simulator
 * ----------------------
 * The R functions validate the user's arguments and pack them into a named list (simBulk(),
 * simCells()) or plain scalars (scanFasta(), the duplication-rate solver). The functions here are
 * thin shims between those R objects and the plain C kernels, which know nothing about SEXP:
 *   C_scanFasta  -> sirat_fasta_read          (names, lengths and duplicate sequences of a FASTA)
 *   C_fastaHeaders -> sirat_fasta_headers     (header lines and lengths of a FASTA, no sequences)
 *   C_simBulk    -> sirat_simreads            (bulk reads, every read pair its own fragment) or
 *                   sirat_simreads_mol        (bulk reads from a finite, PCR-amplified library)
 *   C_atacBuild  -> sirat_atac_build          (ATAC-seq tables shared by all samples)
 *   C_simATAC    -> sirat_simreads or         (ATAC-seq reads of one sample, with the fragment
 *                   sirat_simreads_mol         source sirat_atac_draw)
 *   C_simCells   -> sirat_simcells            (droplet single-cell reads)
 *   C_pcrCopies  -> sirat_pcr_copies          (PCR copy numbers, for the duplication-rate solver)
 *   C_bandSum    -> band_sum                  (marginal count probabilities of the abundance models)
 * Each entry point (1) unpacks its arguments, (2) builds the native inputs (quality profile, FASTA,
 * sampler), (3) calls the kernel and (4) packs the kernel's counts into a named R list. No
 * simulation happens in this file.
 *
 * Error discipline
 * ----------------
 * R's error() does not return: it unwinds the C stack, so native memory allocated with R_Calloc is
 * not released. The same jump happens when an R allocation (allocVector, mkChar) or an R_Calloc
 * runs out of memory. Hence the native objects of an entry point (FASTA, sampler, quality profile,
 * barcode pointers) live in one zero-initialised sirat_held, and the body of the entry point runs
 * under R_UnwindProtect (run_held) with held_free as the cleanup. held_free runs when the body
 * returns and also when anything in the body jumps out, before the jump continues to R; the free
 * functions accept empty or partly built objects (R_Free of NULL does nothing). So an error path
 * simply calls error(), R vectors may be allocated after native memory exists, and nothing native
 * leaks. (Scratch that a kernel allocates for itself is released by that kernel.) Every list
 * lookup (which may itself raise an error, see el) is still done before the first native
 * allocation. R vectors are PROTECTed while further R allocations happen.
 *
 * Seeds
 * -----
 * The kernels use their own 64-bit seeded generator (xoshiro256**). R passes the seed as two
 * doubles hi, lo, whole numbers in [0, 2^32); for the simulations they are drawn from R's own
 * generator (floor(runif(2) * 2^32)), so that set.seed() in R makes a run reproducible, while the
 * duplication-rate solver passes a fixed pair. seed_from_r combines them into one 64-bit value.
 */

#include <stdio.h>
#include <string.h>
#include <R.h>
#include <Rinternals.h>
#include "SIRAT.h"

/* 64-bit seed from a double vector (hi, lo) of whole numbers in [0, 2^32): (hi << 32) | lo, i.e.
   hi * 2^32 + lo, which takes every 64-bit value exactly once over all (hi, lo). */
static uint64_t seed_from_r(SEXP seed2)
{
	uint64_t hi = (uint64_t)REAL(seed2)[0];
	uint64_t lo = (uint64_t)REAL(seed2)[1];
	return (hi << 32) | lo;
}

/*
 * el -- the element of a named list with the given name (linear search over the names; the first
 * match wins). Returns the element; raises an R error, which does not return, if no element has
 * that name, so callers look up everything before allocating native memory.
 */
static SEXP el(SEXP list, const char *name)
{
	SEXP names = getAttrib(list, R_NamesSymbol);
	int k;
	for (k = 0; k < LENGTH(list); k++)
	{
		if (strcmp(CHAR(STRING_ELT(names, k)), name) == 0)
		{
			return VECTOR_ELT(list, k);
		}
	}
	error("internal error: no element '%s' in the list passed to C", name);
	return R_NilValue;
}

/* Native memory held by an entry point; zero-initialised before use, see Error discipline. */
typedef struct
{
	sirat_fasta fa;
	sirat_fasta bg;         /* background records of simBulk while they are read, before moving to fa */
	sirat_sampler sp;
	sirat_qprofile qp;
	const char **bcs;
	sirat_atac atac;
} sirat_held;

/* What an entry point passes to its body: up to two R arguments and the native memory. */
typedef struct
{
	SEXP in[2];
	sirat_held h;
} sirat_call;

/* held_free -- release everything in the sirat_held at data. Called by R_UnwindProtect both after a
   normal return of the body (jump = FALSE) and when the body jumps out (jump = TRUE); in either
   case everything is released, so jump is not used. */
static void held_free(void *data, Rboolean jump)
{
	sirat_held *h = data;
	(void)jump;
	sirat_qprofile_free(&h->qp);
	sirat_sampler_free(&h->sp);
	sirat_atac_free(&h->atac);
	sirat_fasta_free(&h->fa);
	sirat_fasta_free(&h->bg);
	R_Free(h->bcs);
}

/* run_held -- run body(cl) so that held_free(&cl->h) runs afterwards, also if body raises an R
   error or an allocation in it fails; the error then continues to R. Returns the body's value. */
static SEXP run_held(SEXP (*body)(void *), sirat_call *cl)
{
	SEXP cont = PROTECT(R_MakeUnwindCont());
	SEXP out = R_UnwindProtect(body, cl, held_free, &cl->h, cont);
	UNPROTECT(1);
	return out;
}

/* check_interrupt -- R_CheckUserInterrupt for R_ToplevelExec; data is not used. */
static void check_interrupt(void *data)
{
	(void)data;
	R_CheckUserInterrupt();
}

/*
 * sirat_interrupted -- whether the user has asked to interrupt (main thread only).
 * Returns 1 if an interrupt is pending, otherwise 0. The check runs in R_ToplevelExec, so the
 * interrupt does not jump out of the caller: the caller stops, releases everything and reports.
 */
int sirat_interrupted(void)
{
	return R_ToplevelExec(check_interrupt, NULL) == FALSE;
}

/* new_call -- a zeroed sirat_call with the R arguments a and b (b may be R_NilValue). */
static void new_call(sirat_call *cl, SEXP a, SEXP b)
{
	memset(cl, 0, sizeof(sirat_call));
	cl->in[0] = a;
	cl->in[1] = b;
}

/*
 * fasta_to_list -- fill elements 0-2 of the output list out from the loaded FASTA fa:
 *   name   (character) transcript names in FASTA order;
 *   length (integer)   sequence lengths;
 *   first  (integer)   for each transcript, the 1-based index of the first transcript with an
 *                      identical sequence (its own index when the sequence is unique); the kernel
 *                      returns 0-based indices and 1 is added here.
 * Side effect: allocates the three vectors (protected afterwards by being stored in out, which the
 * caller has PROTECTed) and sets entries 0-2 of the names vector.
 */
static void fasta_to_list(const sirat_fasta *fa, SEXP out, SEXP names)
{
	SEXP nm = PROTECT(allocVector(STRSXP, fa->n));
	SEXP len = PROTECT(allocVector(INTSXP, fa->n));
	SEXP first = PROTECT(allocVector(INTSXP, fa->n));
	int k;
	sirat_fasta_first(fa, INTEGER(first));
	for (k = 0; k < fa->n; k++)
	{
		SET_STRING_ELT(nm, k, mkChar(fa->name[k]));
		INTEGER(len)[k] = fa->len[k];
		INTEGER(first)[k] += 1;
	}
	SET_VECTOR_ELT(out, 0, nm);
	SET_VECTOR_ELT(out, 1, len);
	SET_VECTOR_ELT(out, 2, first);
	SET_STRING_ELT(names, 0, mkChar("name"));
	SET_STRING_ELT(names, 1, mkChar("length"));
	SET_STRING_ELT(names, 2, mkChar("first"));
	UNPROTECT(3);
}

/*
 * C_scanFasta -- names, lengths and duplicate structure of the sequences in a FASTA file, without
 * simulating anything (called by scanFasta()).
 * Input: file, the path (character scalar); simplify (logical scalar), cut each name at the first
 * space or "|".
 * Output: list(name, length, first), see fasta_to_list. Raises an R error with the reader's message
 * if the file cannot be read (the reader frees its memory before returning the failure). The body
 * scanfasta_body runs under run_held, which frees the FASTA afterwards.
 */
static SEXP scanfasta_body(void *data)
{
	sirat_call *cl = data;
	sirat_fasta *fa = &cl->h.fa;
	char msg[SIRAT_MSG_LEN];
	SEXP out;
	SEXP names;

	if (sirat_fasta_read(CHAR(STRING_ELT(cl->in[0], 0)), asLogical(cl->in[1]), fa, msg))
	{
		error("%s", msg);
	}
	out = PROTECT(allocVector(VECSXP, 3));
	names = PROTECT(allocVector(STRSXP, 3));
	fasta_to_list(fa, out, names);
	setAttrib(out, R_NamesSymbol, names);
	UNPROTECT(2);
	return out;
}

SEXP C_scanFasta(SEXP file, SEXP simplify)
{
	sirat_call cl;
	new_call(&cl, file, simplify);
	return run_held(scanfasta_body, &cl);
}

/*
 * C_fastaHeaders -- the header lines and sequence lengths of a FASTA file without its sequences
 * (simBulk reads the shares line and the record descriptions of a background file with it).
 * Input: file, the path (character scalar).
 * Output: list(header (character, each header line after '>'), length (integer, sequence
 * characters under each header; 0 for a ">#" comment line)). The body runs under run_held, which
 * frees the native table afterwards, also on an error.
 */
static SEXP fastaheaders_body(void *data)
{
	sirat_call *cl = data;
	sirat_fasta *fa = &cl->h.fa;
	char msg[SIRAT_MSG_LEN];
	SEXP out;
	SEXP names;
	SEXP hd;
	SEXP ln;
	int k;

	if (sirat_fasta_headers(CHAR(STRING_ELT(cl->in[0], 0)), fa, msg))
	{
		error("%s", msg);
	}
	out = PROTECT(allocVector(VECSXP, 2));
	names = PROTECT(allocVector(STRSXP, 2));
	hd = PROTECT(allocVector(STRSXP, fa->n));
	ln = PROTECT(allocVector(INTSXP, fa->n));
	for (k = 0; k < fa->n; k++)
	{
		SET_STRING_ELT(hd, k, mkChar(fa->name[k]));
		INTEGER(ln)[k] = fa->len[k];
	}
	SET_VECTOR_ELT(out, 0, hd);
	SET_VECTOR_ELT(out, 1, ln);
	SET_STRING_ELT(names, 0, mkChar("header"));
	SET_STRING_ELT(names, 1, mkChar("length"));
	setAttrib(out, R_NamesSymbol, names);
	UNPROTECT(4);
	return out;
}

SEXP C_fastaHeaders(SEXP file)
{
	sirat_call cl;
	new_call(&cl, file, R_NilValue);
	return run_held(fastaheaders_body, &cl);
}

/*
 * qprofile_build -- build the native quality profile p from the named list made by the R helper
 * .profileForC(). The list elements (double arrays, column-major as R stores them; suffix 1 is
 * R1, suffix 2 is R2):
 *   symbols          one string of the K quality characters, one per Markov-chain state;
 *   quality          integer vector of their K Phred values;
 *   classprob        C x C joint probabilities of the quality classes (R1 class, R2 class); the
 *                    number of classes C is taken from its number of rows;
 *   init1, init2     C x K initial state distributions per class;
 *   trans1, trans2   K x K x (T - 1) x C transition probabilities [from, to, cycle, class];
 *   error1, error2   T x K substitution-error probabilities per cycle and state;
 *   subst1, subst2   4 x 4 substitution matrices [true base, read base] over A, C, G, T;
 *   length           T, the number of cycles.
 * The dimensions are checked in R; sirat_qprofile_init (reads.c) turns the arrays into cumulative
 * sampling tables. All elements are looked up (as initialisers and as call arguments) before
 * sirat_qprofile_init allocates anything, so a lookup error leaks nothing.
 * Side effect: tables allocated with R_Calloc; release with sirat_qprofile_free.
 */
static void qprofile_build(sirat_qprofile *p, SEXP x)
{
	const double *in[2] = {REAL(el(x, "init1")), REAL(el(x, "init2"))};
	const double *tr[2] = {REAL(el(x, "trans1")), REAL(el(x, "trans2"))};
	const double *er[2] = {REAL(el(x, "error1")), REAL(el(x, "error2"))};
	const double *su[2] = {REAL(el(x, "subst1")), REAL(el(x, "subst2"))};
	SEXP cp = el(x, "classprob");
	sirat_qprofile_init(p, CHAR(STRING_ELT(el(x, "symbols"), 0)), INTEGER(el(x, "quality")), asInteger(el(x, "length")), nrows(cp), REAL(cp), in, tr, er, su);
}

/* unpack_illumina -- Illumina read names in opt from illum, list(instrument, flowcell, index
   (character), run, lanes (integer)). Only R lookups. */
static void unpack_illumina(SEXP illum, sirat_read_opts *opt)
{
	opt->illumina = 1;
	opt->instrument = CHAR(STRING_ELT(el(illum, "instrument"), 0));
	opt->run = asInteger(el(illum, "run"));
	opt->flowcell = CHAR(STRING_ELT(el(illum, "flowcell"), 0));
	opt->index = CHAR(STRING_ELT(el(illum, "index"), 0));
	opt->lanes = asInteger(el(illum, "lanes"));
}

/*
 * unpack_opts -- the read options (opt) and library-molecule options (mo) of a simulation from
 * its argument list, shared by simBulk and simATAC: read.length, nfrag, truth, strand, nthreads,
 * level, optical, rt, dimer, illum and mol as described at C_simBulk. Both structs are zeroed
 * first; opt.qp and opt.unstranded stay NULL. Only R lookups, no native allocation.
 */
static void unpack_opts(SEXP args, sirat_read_opts *opt, sirat_mol_opts *mo)
{
	SEXP illum = el(args, "illum");
	SEXP mol = el(args, "mol");
	SEXP rt = el(args, "rt");
	*opt = (sirat_read_opts){0};
	*mo = (sirat_mol_opts){0};
	opt->read_length = asInteger(el(args, "read.length"));
	opt->n_frag = asInteger(el(args, "nfrag"));
	opt->truth = asLogical(el(args, "truth"));
	opt->strandedness = asReal(el(args, "strand"));
	opt->nthreads = sirat_threads(asInteger(el(args, "nthreads")));
	opt->level = asInteger(el(args, "level"));
	opt->optical = asReal(el(args, "optical"));
	opt->rt[0] = CHAR(STRING_ELT(rt, 0));
	opt->rt[1] = CHAR(STRING_ELT(rt, 1));
	opt->rtlen[0] = (int)strlen(opt->rt[0]);
	opt->rtlen[1] = (int)strlen(opt->rt[1]);
	opt->dimer = asReal(el(args, "dimer"));
	if (!isNull(illum))
	{
		unpack_illumina(illum, opt);
	}
	if (!isNull(mol))
	{
		mo->complexity = asReal(el(mol, "complexity"));
		mo->cycles = asInteger(el(mol, "cycles"));
		mo->eta = asReal(el(mol, "eta"));
		mo->eta_a = asReal(el(mol, "eta.a"));
		mo->eta_b = asReal(el(mol, "eta.b"));
		mo->pcr_err = asReal(el(mol, "pcr.err"));
		mo->umi_len = asInteger(el(mol, "umi.len"));
		mo->umi_loc = asInteger(el(mol, "umi.loc"));
		mo->spacer = CHAR(STRING_ELT(el(mol, "spacer"), 0));
		mo->spacer_len = (int)strlen(mo->spacer);
		mo->shuffle_global = asLogical(el(mol, "global"));
		mo->truth_table = asLogical(el(mol, "table"));
		mo->tmpdir = CHAR(STRING_ELT(el(mol, "tmpdir"), 0));
	}
}

/*
 * bulk_background -- append the background records of bg (see C_simBulk) to the transcripts in fa.
 * bgfa is the held table the background file is read into (freed by held_free on any error) and is
 * empty again when the records have moved to fa.
 * Input: *ex, the expression levels of the fa->n transcripts. Output: *ex, *group and opt->unstranded
 * point to the weights, groups (0 for a transcript) and unstranded flags (intergenic records) of
 * all records, in memory that R releases at the end of the call; *share points to the group shares.
 * Raises an R error if the background file cannot be read or has changed.
 */
static void bulk_background(sirat_fasta *fa, sirat_fasta *bgfa, SEXP bg, const double **ex, const int **group, const double **share, sirat_read_opts *opt)
{
	const char *bgfile = CHAR(STRING_ELT(el(bg, "file"), 0));
	SEXP bgweight = el(bg, "weight");
	SEXP bggroup = el(bg, "group");
	SEXP bgshare = el(bg, "share");
	char msg[SIRAT_MSG_LEN];
	int nt = fa->n;
	double *ex2;
	int *g2;
	unsigned char *us;
	int k;
	if (sirat_fasta_read(bgfile, 1, bgfa, msg))
	{
		error("background file: %s", msg);
	}
	if (bgfa->n != LENGTH(bgweight))
	{
		error("the background file has changed since its headers were read");
	}
	sirat_fasta_append(fa, bgfa);
	ex2 = (double *)R_alloc(fa->n, sizeof(double));
	g2 = (int *)R_alloc(fa->n, sizeof(int));
	us = (unsigned char *)R_alloc(fa->n, sizeof(unsigned char));
	for (k = 0; k < fa->n; k++)
	{
		ex2[k] = k < nt ? (*ex)[k] : REAL(bgweight)[k - nt];
		g2[k] = k < nt ? 0 : INTEGER(bggroup)[k - nt];
		us[k] = g2[k] == 2;
	}
	*ex = ex2;
	*group = g2;
	*share = REAL(bgshare);
	opt->unstranded = us;
}

/*
 * C_simBulk --bulk paired-end simulation: read the FASTA file once, build the fragment sampler from
 * the expression levels, simulate the read pairs and write the FASTQ files.
 * Input: args, the named list built by simBulk(), with elements
 *   file, prefix       (character) FASTA path and output path prefix;
 *   simplify, truth    (logical) cut transcript names at the first space or "|"; write the true
 *                      transcript, positions and fragment length into the read names;
 *   expr               (double, one per transcript in FASTA order) expression levels, the
 *                      per-sample weights from which transcripts are drawn (must match the
 *                      number of transcripts, checked here);
 *   read.length        (integer) r, bases per read;
 *   nfrag              (integer) N, read pairs;
 *   fmin, fmax         (integer) range of fragment lengths;
 *   fmean, fsd         (double) mean and sd of the fragment-length distribution;
 *   wlen               NULL, or double weights of the fragment lengths fmin..fmax (length
 *                      fmax - fmin + 1, checked here); passed to the sampler with fmean and fsd;
 *   degr               (double) degradation rate per base (0 = no degradation bias);
 *   gcw                NULL, or 21 double weights of fragment GC content 0, 0.05, ..., 1;
 *   strand             (double) strandedness S in [-1, 1]: R1 is sense with probability (1 + S) / 2;
 *   qprof              NULL (all qualities 'H', no sequencing errors) or the profile list
 *                      described at qprofile_build;
 *   rt                 (character, length 2) read-through of R1 and R2 after a short insert;
 *   optical, dimer     (double) probability that a read pair is an optical copy of the previous
 *                      one, and that it is an adapter dimer;
 *   illum              NULL for simple names @R<number>, or list(instrument, flowcell, index
 *                      (character), run, lanes (integer)) for Illumina names;
 *   mol                NULL for the engine in which every read pair is its own fragment, or
 *                      list(complexity (double, number of unique molecules; 0 = one per read
 *                      pair), cycles (integer, PCR cycles), eta (double, mean PCR efficiency),
 *                      eta.a, eta.b (double, Beta parameters of a per-molecule efficiency; a = 0
 *                      means fixed eta), pcr.err (double, substitution probability per base per
 *                      new copy), umi.len (integer, UMI length; 0 = none), umi.loc (integer, 0 = I1
 *                      file, 1 = inline in R1, 2 = inline in R2, 3 = read name), spacer (character,
 *                      bases after an inline UMI), global (logical, shuffle all reads rather than
 *                      within chunks), table (logical, write the molecule table), tmpdir
 *                      (character, directory for the temporary files of the global shuffle))
 *                      for the engine with a finite PCR-amplified library;
 *   bg                 NULL, or list(file (character, the background FASTA, read with names cut at
 *                      the first space), weight (double, one per background record: the summed
 *                      expression of an intronic record's transcripts, 1 otherwise), group (integer,
 *                      one per record: 1 intronic, 2 intergenic, 3 rRNA), share (double, length 4:
 *                      0, then the shares of the three groups)); the records are appended to the
 *                      transcripts, each group is drawn with its share (sirat_sampler_build), and
 *                      intergenic records take either strand whatever the strandedness;
 *   nthreads, level    (integer) requested threads (capped by sirat_threads) and gzip level 0-9;
 *   seed               (double, length 2) the 64-bit seed as (hi, lo), see seed_from_r.
 * Output: a named list, vectors of one entry per record in FASTA order (the transcripts, then the
 * background records when bg is given) unless stated:
 *   name, length, first  as in fasta_to_list;
 *   nreads               (integer) read pairs from each transcript, optical copies included;
 *   efflen               (double) effective length of each transcript computed by the sampler;
 *   noptical             (integer) read pairs that are optical copies;
 *   ndimer               (double, one number) adapter-dimer read pairs;
 * and, only when mol is given,
 *   nmolecules           (integer) library molecules of each transcript;
 *   nobserved            (integer) molecules with at least one read pair.
 * Side effect: writes <prefix>_R1.fastq.gz and <prefix>_R2.fastq.gz, and with mol possibly
 * <prefix>_I1.fastq.gz and <prefix>_molecules.tsv.gz. Errors are raised with the kernel's message;
 * the body simbulk_body runs under run_held, which releases the native memory in every case.
 */
static SEXP simbulk_body(void *data)
{
	sirat_call *cl = data;
	SEXP args = cl->in[0];
	sirat_fasta *fa = &cl->h.fa;
	sirat_sampler *sp = &cl->h.sp;
	sirat_qprofile *qp = &cl->h.qp;
	sirat_read_opts opt;
	sirat_mol_opts mo;
	sirat_frags fs;
	char msg[SIRAT_MSG_LEN];
	sirat_fragmodel fm;
	SEXP qprof = el(args, "qprof");
	SEXP wlen = el(args, "wlen");
	SEXP gcw = el(args, "gcw");
	SEXP mol = el(args, "mol");
	SEXP expr = el(args, "expr");
	SEXP bg = el(args, "bg");
	const double *ex;
	const int *group = NULL;
	const double *share = NULL;
	const char *file = CHAR(STRING_ELT(el(args, "file"), 0));
	const char *prefix = CHAR(STRING_ELT(el(args, "prefix"), 0));
	int simplify = asLogical(el(args, "simplify"));
	uint64_t seed = seed_from_r(el(args, "seed"));
	int nout = isNull(mol) ? 7 : 9;
	SEXP out;
	SEXP names;
	SEXP nreads;
	SEXP nmol;
	SEXP nobs;
	SEXP efflen;
	SEXP nopt;
	SEXP ndim;
	int bad;
	int k;

	/* unpack the options before any native allocation (the background lists are read in
	   bulk_background; run_held frees the native memory on any error) */
	unpack_opts(args, &opt, &mo);
	fm.m = asInteger(el(args, "fmin"));
	fm.M = asInteger(el(args, "fmax"));
	fm.mu = asReal(el(args, "fmean"));
	fm.sd = asReal(el(args, "fsd"));
	fm.wlen = isNull(wlen) ? NULL : REAL(wlen);
	fm.delta = asReal(el(args, "degr"));
	fm.gcw = isNull(gcw) ? NULL : REAL(gcw);
	/* cheap guard; simBulk() builds wlen for exactly fmin..fmax */
	if (!isNull(wlen) && LENGTH(wlen) != fm.M - fm.m + 1)
	{
		error("the fragment-length weights must cover fragment.length.min to fragment.length.max");
	}

	/* native allocations: quality profile (its lookups come first), FASTA, sampler; run_held frees
	   them after the body, also on an error */
	if (!isNull(qprof))
	{
		qprofile_build(qp, qprof);
		opt.qp = qp;
	}
	if (sirat_fasta_read(file, simplify, fa, msg))
	{
		error("%s", msg);
	}
	if (LENGTH(expr) != fa->n)
	{
		error("expression.levels has %d values but the FASTA file has %d transcripts.", LENGTH(expr), fa->n);
	}
	ex = REAL(expr);
	if (!isNull(bg))
	{
		bulk_background(fa, &cl->h.bg, bg, &ex, &group, &share, &opt);
	}
	if (sirat_sampler_build(sp, fa->len, ex, fa->n, &fm, fa->seq, group, share, opt.nthreads, msg))
	{
		error("%s", msg);
	}

	out = PROTECT(allocVector(VECSXP, nout));
	names = PROTECT(allocVector(STRSXP, nout));
	fasta_to_list(fa, out, names);
	nreads = PROTECT(allocVector(INTSXP, fa->n));
	efflen = PROTECT(allocVector(REALSXP, fa->n));
	nopt = PROTECT(allocVector(INTSXP, fa->n));
	ndim = PROTECT(allocVector(REALSXP, 1));
	nmol = PROTECT(allocVector(INTSXP, fa->n));
	nobs = PROTECT(allocVector(INTSXP, fa->n));
	REAL(ndim)[0] = 0;
	for (k = 0; k < fa->n; k++)
	{
		INTEGER(nreads)[k] = 0;
		REAL(efflen)[k] = sp->eff[k];
		INTEGER(nopt)[k] = 0;
		INTEGER(nmol)[k] = 0;
		INTEGER(nobs)[k] = 0;
	}

	/* the engines draw from the transcript sampler, one count slot per record */
	fs = (sirat_frags){sirat_draw_rna, sp, fa->n, sp->M, NULL};
	if (isNull(mol))
	{
		bad = sirat_simreads(fa, &fs, prefix, &opt, seed, INTEGER(nreads), INTEGER(nopt), REAL(ndim), msg);
	}
	else
	{
		bad = sirat_simreads_mol(fa, &fs, prefix, &opt, &mo, seed, INTEGER(nreads), INTEGER(nmol), INTEGER(nobs), INTEGER(nopt), REAL(ndim), msg);
	}
	if (bad)
	{
		error("%s", msg);
	}

	SET_VECTOR_ELT(out, 3, nreads);
	SET_STRING_ELT(names, 3, mkChar("nreads"));
	SET_VECTOR_ELT(out, 4, efflen);
	SET_STRING_ELT(names, 4, mkChar("efflen"));
	SET_VECTOR_ELT(out, 5, nopt);
	SET_STRING_ELT(names, 5, mkChar("noptical"));
	SET_VECTOR_ELT(out, 6, ndim);
	SET_STRING_ELT(names, 6, mkChar("ndimer"));
	if (nout == 9)
	{
		SET_VECTOR_ELT(out, 7, nmol);
		SET_STRING_ELT(names, 7, mkChar("nmolecules"));
		SET_VECTOR_ELT(out, 8, nobs);
		SET_STRING_ELT(names, 8, mkChar("nobserved"));
	}
	setAttrib(out, R_NamesSymbol, names);
	UNPROTECT(8);
	return out;
}

SEXP C_simBulk(SEXP args)
{
	sirat_call cl;
	new_call(&cl, args, R_NilValue);
	return run_held(simbulk_body, &cl);
}

/*
 * atac_regions -- the 0-based genome record of each region, from the unique chromosome names
 * chrnames and the 0-based index chrid of each region into them. The array is R_alloc memory,
 * released by R at the end of the call. Raises an R error listing up to five chromosome names that
 * are not records of the genome, or naming the first region whose window of width W does not fit
 * on its record.
 */
static int *atac_regions(const sirat_fasta *fa, SEXP chrnames, SEXP chrid, SEXP summit, int W)
{
	int nc = LENGTH(chrnames);
	int K = LENGTH(chrid);
	int *rec = (int *)R_alloc(nc, sizeof(int));
	int *chr = (int *)R_alloc(K, sizeof(int));
	char miss[SIRAT_MSG_LEN];
	int nmiss = 0;
	int c;
	int i;
	miss[0] = 0;
	for (c = 0; c < nc; c++)
	{
		const char *nm = CHAR(STRING_ELT(chrnames, c));
		rec[c] = -1;
		for (i = 0; i < fa->n && rec[c] < 0; i++)
		{
			if (strcmp(fa->name[i], nm) == 0)
			{
				rec[c] = i;
			}
		}
		if (rec[c] < 0)
		{
			if (nmiss < 5 && strlen(miss) + strlen(nm) + 3 < sizeof(miss))
			{
				strcat(miss, nmiss ? ", " : "");
				strcat(miss, nm);
			}
			nmiss++;
		}
	}
	if (nmiss > 0)
	{
		error("%d chromosome%s of the regions %s not in genome.file: %s%s", nmiss, nmiss > 1 ? "s" : "", nmiss > 1 ? "are" : "is", miss, nmiss > 5 ? ", ..." : "");
	}
	for (i = 0; i < K; i++)
	{
		int z = INTEGER(summit)[i];
		chr[i] = rec[INTEGER(chrid)[i]];
		if (z - W / 2 + 1 < 1 || z + W / 2 > fa->len[chr[i]])
		{
			error("the window of region %d (summit %d) does not fit on %s (%d bases)", i + 1, z, fa->name[chr[i]], fa->len[chr[i]]);
		}
	}
	return chr;
}

/* atac_init -- sirat_atac_init on the genome fa with the presets and regions of args (see C_atacBuild);
   raises an R error with the kernel's message. */
static void atac_init(sirat_atac *a, const sirat_fasta *fa, SEXP args, const int *chr)
{
	char msg[SIRAT_MSG_LEN];
	SEXP tn5 = el(args, "tn5");
	SEXP summit = el(args, "summit");
	sirat_atac_presets ps;
	ps.lmin = asInteger(el(args, "lmin"));
	ps.lmax = asInteger(el(args, "lmax"));
	ps.brk = INTEGER(el(args, "brk"));
	ps.lenw = REAL(el(args, "lenw"));
	ps.offw = REAL(el(args, "offw"));
	ps.bglenw = REAL(el(args, "bglenw"));
	ps.tn5 = isNull(tn5) ? NULL : REAL(tn5);
	if (sirat_atac_init(a, fa, LENGTH(summit), chr, INTEGER(summit), &ps, msg))
	{
		error("%s", msg);
	}
}

/*
 * C_atacBuild -- the tables of atacSampler() that all samples share (sirat_atac_build).
 * Input: args, the named list built by atacSampler(), with elements
 *   file               (character) genome FASTA, record names cut at the first space or "|";
 *   chrnames, chrid    (character; integer, one per region) unique chromosome names, and the 0-based
 *                      index of each region's chromosome in chrnames;
 *   summit             (integer, one per region) 1-based summits;
 *   W, n               (integer) window width (even) and proposals per region and class;
 *   lmin, lmax, brk    (integer) length range and the longest lengths of classes 1-3;
 *   lenw, bglenw       (double, lmax - lmin + 1) weights of region and background fragment lengths;
 *   offw               (double, 4 x 500) midpoint-offset weights of the classes, offsets -249..250;
 *   tn5                NULL or (double, 4 x 13) log2 Tn5 ratios, rows A C G T, offsets -6..6;
 *   seed, nthreads     as in C_simBulk.
 * Output: list(omega (double K x 4 x 3 x 21), ml, mr (double, per region), hasn (integer 0/1, per
 * region), name, length (the genome records), bgint (integer, lengths of the nuclear intervals of
 * A, C, G, T of at least lmin bases), chrm (double, total length of the chrM intervals), wmax
 * (double, the global Tn5 bound of one end)). Runs under run_held.
 */
static SEXP atacbuild_body(void *data)
{
	sirat_call *cl = data;
	SEXP args = cl->in[0];
	sirat_fasta *fa = &cl->h.fa;
	sirat_atac *a = &cl->h.atac;
	char msg[SIRAT_MSG_LEN];
	const char *file = CHAR(STRING_ELT(el(args, "file"), 0));
	SEXP chrnames = el(args, "chrnames");
	SEXP chrid = el(args, "chrid");
	SEXP summit = el(args, "summit");
	int W = asInteger(el(args, "W"));
	int n = asInteger(el(args, "n"));
	uint64_t seed = seed_from_r(el(args, "seed"));
	int nthreads = sirat_threads(asInteger(el(args, "nthreads")));
	int K = LENGTH(summit);
	const char *names[9] = {"omega", "ml", "mr", "hasn", "name", "length", "bgint", "chrm", "wmax"};
	SEXP out;
	SEXP nm;
	SEXP omega;
	SEXP dim;
	SEXP bgint;
	int *chr;
	int nbg = 0;
	double mtlen = 0;
	int k;

	if (sirat_fasta_read(file, 1, fa, msg))
	{
		error("%s", msg);
	}
	chr = atac_regions(fa, chrnames, chrid, summit, W);
	atac_init(a, fa, args, chr);

	out = PROTECT(allocVector(VECSXP, 9));
	nm = PROTECT(allocVector(STRSXP, 9));
	omega = PROTECT(allocVector(REALSXP, (R_xlen_t)K * 252));
	dim = PROTECT(allocVector(INTSXP, 4));
	INTEGER(dim)[0] = K;
	INTEGER(dim)[1] = 4;
	INTEGER(dim)[2] = 3;
	INTEGER(dim)[3] = 21;
	setAttrib(omega, R_DimSymbol, dim);
	for (k = 0; k < K * 252; k++)
	{
		REAL(omega)[k] = 0;
	}
	SET_VECTOR_ELT(out, 0, omega);
	SET_VECTOR_ELT(out, 1, allocVector(REALSXP, K));
	SET_VECTOR_ELT(out, 2, allocVector(REALSXP, K));
	SET_VECTOR_ELT(out, 3, allocVector(INTSXP, K));
	sirat_atac_build(a, W, n, seed, nthreads, REAL(omega), REAL(VECTOR_ELT(out, 1)), REAL(VECTOR_ELT(out, 2)), INTEGER(VECTOR_ELT(out, 3)));

	SET_VECTOR_ELT(out, 4, allocVector(STRSXP, fa->n));
	SET_VECTOR_ELT(out, 5, allocVector(INTSXP, fa->n));
	for (k = 0; k < fa->n; k++)
	{
		SET_STRING_ELT(VECTOR_ELT(out, 4), k, mkChar(fa->name[k]));
		INTEGER(VECTOR_ELT(out, 5))[k] = fa->len[k];
	}
	for (k = 0; k < a->nint; k++)
	{
		if (a->imt[k])
		{
			mtlen += a->ilen[k];
		}
		else
		{
			nbg++;
		}
	}
	bgint = PROTECT(allocVector(INTSXP, nbg));
	nbg = 0;
	for (k = 0; k < a->nint; k++)
	{
		if (!a->imt[k])
		{
			INTEGER(bgint)[nbg++] = a->ilen[k];
		}
	}
	SET_VECTOR_ELT(out, 6, bgint);
	SET_VECTOR_ELT(out, 7, ScalarReal(mtlen));
	SET_VECTOR_ELT(out, 8, ScalarReal(a->wmax));
	for (k = 0; k < 9; k++)
	{
		SET_STRING_ELT(nm, k, mkChar(names[k]));
	}
	setAttrib(out, R_NamesSymbol, nm);
	UNPROTECT(5);
	return out;
}

SEXP C_atacBuild(SEXP args)
{
	sirat_call cl;
	new_call(&cl, args, R_NilValue);
	return run_held(atacbuild_body, &cl);
}

/*
 * C_simATAC -- the reads of one ATAC-seq sample: the read engines of simBulk with the ATAC-seq
 * fragment source (sirat_atac_draw).
 * Input: args, the named list built by simATAC(): the genome, region and preset elements of
 * C_atacBuild (file, chrnames, chrid, summit, W, lmin, lmax, brk, lenw, offw, bglenw, tn5);
 *   ml, mr, hasn       the per-region tables of C_atacBuild;
 *   w                  (double, per region) region weights a*_ij abar_ij of the sample;
 *   pim                (double, 4) proposal shares of the fragment classes of the sample;
 *   pisig, pimt        (double) share of region fragments among the nuclear ones; share of chrM;
 *   gcw                NULL or 21 double GC weights (maximum 1);
 *   srcname            (character, K + 2) names of the regions, then "background" and "chrM";
 *   prefix, qprof, seed and the read and molecule options read by unpack_opts (strand is 0).
 * Output: list(nreads, noptical (integer, per source: K regions, background, chrM), ndimer
 * (double)) and, with mol, nmolecules and nobserved per source. Side effect: the FASTQ files (and
 * molecule table) as for simBulk. Runs under run_held.
 */
static SEXP simatac_body(void *data)
{
	sirat_call *cl = data;
	SEXP args = cl->in[0];
	sirat_fasta *fa = &cl->h.fa;
	sirat_atac *a = &cl->h.atac;
	sirat_qprofile *qp = &cl->h.qp;
	sirat_read_opts opt;
	sirat_mol_opts mo;
	sirat_frags fs;
	char msg[SIRAT_MSG_LEN];
	const char *file = CHAR(STRING_ELT(el(args, "file"), 0));
	const char *prefix = CHAR(STRING_ELT(el(args, "prefix"), 0));
	SEXP chrnames = el(args, "chrnames");
	SEXP chrid = el(args, "chrid");
	SEXP summit = el(args, "summit");
	SEXP srcname = el(args, "srcname");
	SEXP gcw = el(args, "gcw");
	SEXP qprof = el(args, "qprof");
	SEXP mol = el(args, "mol");
	SEXP w = el(args, "w");
	SEXP pim = el(args, "pim");
	SEXP ml = el(args, "ml");
	SEXP mr = el(args, "mr");
	SEXP hasn = el(args, "hasn");
	int W = asInteger(el(args, "W"));
	int lmax = asInteger(el(args, "lmax"));
	double pisig = asReal(el(args, "pisig"));
	double pimt = asReal(el(args, "pimt"));
	uint64_t seed = seed_from_r(el(args, "seed"));
	int K = LENGTH(summit);
	int nout = isNull(mol) ? 3 : 5;
	const char *names[5] = {"nreads", "noptical", "ndimer", "nmolecules", "nobserved"};
	const char **sn;
	SEXP out;
	SEXP nm;
	int *chr;
	int bad;
	int k;

	unpack_opts(args, &opt, &mo);
	sn = (const char **)R_alloc(K + 2, sizeof(const char *));
	for (k = 0; k < K + 2; k++)
	{
		sn[k] = CHAR(STRING_ELT(srcname, k));
	}

	/* native allocations: quality profile, genome, ATAC-seq tables; run_held frees them */
	if (!isNull(qprof))
	{
		qprofile_build(qp, qprof);
		opt.qp = qp;
	}
	if (sirat_fasta_read(file, 1, fa, msg))
	{
		error("%s", msg);
	}
	chr = atac_regions(fa, chrnames, chrid, summit, W);
	atac_init(a, fa, args, chr);
	if (sirat_atac_sampler(a, REAL(w), REAL(pim), pisig, pimt, isNull(gcw) ? NULL : REAL(gcw), REAL(ml), REAL(mr), INTEGER(hasn), msg))
	{
		error("%s", msg);
	}

	out = PROTECT(allocVector(VECSXP, nout));
	nm = PROTECT(allocVector(STRSXP, nout));
	for (k = 0; k < nout; k++)
	{
		SET_VECTOR_ELT(out, k, k == 2 ? allocVector(REALSXP, 1) : allocVector(INTSXP, K + 2));
		SET_STRING_ELT(nm, k, mkChar(names[k]));
	}
	REAL(VECTOR_ELT(out, 2))[0] = 0;
	for (k = 0; k < K + 2; k++)
	{
		INTEGER(VECTOR_ELT(out, 0))[k] = 0;
		INTEGER(VECTOR_ELT(out, 1))[k] = 0;
		if (nout == 5)
		{
			INTEGER(VECTOR_ELT(out, 3))[k] = 0;
			INTEGER(VECTOR_ELT(out, 4))[k] = 0;
		}
	}

	fs = (sirat_frags){sirat_atac_draw, a, K + 2, lmax, sn};
	if (isNull(mol))
	{
		bad = sirat_simreads(fa, &fs, prefix, &opt, seed, INTEGER(VECTOR_ELT(out, 0)), INTEGER(VECTOR_ELT(out, 1)), REAL(VECTOR_ELT(out, 2)), msg);
	}
	else
	{
		bad = sirat_simreads_mol(fa, &fs, prefix, &opt, &mo, seed, INTEGER(VECTOR_ELT(out, 0)), INTEGER(VECTOR_ELT(out, 3)), INTEGER(VECTOR_ELT(out, 4)), INTEGER(VECTOR_ELT(out, 1)), REAL(VECTOR_ELT(out, 2)), msg);
	}
	if (bad)
	{
		error("%s", msg);
	}
	setAttrib(out, R_NamesSymbol, nm);
	UNPROTECT(2);
	return out;
}

SEXP C_simATAC(SEXP args)
{
	sirat_call cl;
	new_call(&cl, args, R_NilValue);
	return run_held(simatac_body, &cl);
}

/* unpack_cell_opts -- the read options (opt) and droplet options (co) of simCells from its argument
   list (see C_simCells); names are always Illumina style. Both structs are zeroed first; opt.qp and
   co.barcode stay NULL. Only R lookups, no native allocation. */
static void unpack_cell_opts(SEXP args, sirat_read_opts *opt, sirat_cell_opts *co)
{
	SEXP bc = el(args, "barcodes");
	SEXP startcum = el(args, "startcum");
	SEXP mcell = el(args, "mcell");
	*opt = (sirat_read_opts){0};
	*co = (sirat_cell_opts){0};
	opt->n_frag = asInteger(el(args, "nreads"));
	opt->truth = asLogical(el(args, "truth"));
	opt->nthreads = sirat_threads(asInteger(el(args, "nthreads")));
	opt->level = asInteger(el(args, "level"));
	opt->optical = asReal(el(args, "optical"));
	unpack_illumina(el(args, "illum"), opt);
	co->ncell = LENGTH(bc);
	co->bc_len = asInteger(el(args, "bc.len"));
	co->umi_len = asInteger(el(args, "umi.len"));
	co->r1_len = asInteger(el(args, "r1.len"));
	co->r2_len = asInteger(el(args, "r2.len"));
	co->index_len = asInteger(el(args, "index.len"));
	co->nmol = (uint64_t)LENGTH(mcell);
	co->mcell = INTEGER(mcell);
	co->mtx = INTEGER(el(args, "mtx"));
	co->startcum = REAL(startcum);
	co->smax = LENGTH(startcum);
	co->tso = CHAR(STRING_ELT(el(args, "tso"), 0));
	co->tso_len = (int)strlen(co->tso);
	co->tso_rate = asReal(el(args, "tso.rate"));
	co->tso_5prime = asReal(el(args, "tso.5prime"));
	co->cycles = asInteger(el(args, "cycles"));
	co->eta = asReal(el(args, "eta"));
	co->eta_a = asReal(el(args, "eta.a"));
	co->eta_b = asReal(el(args, "eta.b"));
	co->pcr_err = asReal(el(args, "pcr.err"));
	co->shuffle_global = asLogical(el(args, "global"));
	co->tmpdir = CHAR(STRING_ELT(el(args, "tmpdir"), 0));
	co->truth_table = asLogical(el(args, "table"));
}

/*
 * C_simCells -- droplet single-cell simulation: the molecules (cell, transcript) are given by R;
 * PCR, read sampling and FASTQ writing happen in sirat_simcells.
 * Input: args, the named list built by simCells(), with elements
 *   file, prefix         (character) FASTA path and output path prefix;
 *   simplify, truth      (logical) cut transcript names at the first space or "|"; truth in names;
 *   qprof                NULL (all qualities 'H', no sequencing errors) or the profile list
 *                        described at qprofile_build;
 *   nreads               (integer) read pairs in the library;
 *   barcodes             (character, one per cell) cell barcodes, bc.len characters each;
 *   bc.len, umi.len      (integer) barcode and UMI lengths at the start of R1;
 *   r1.len, r2.len       (integer) lengths of R1 (barcode, UMI, then poly-T) and of the cDNA read R2;
 *   index.len            (integer) sample index read length (0 = no I1 file);
 *   mcell, mtx           (integer, one per molecule, 0-based) cell and transcript of each molecule;
 *                        checked here to lie within the barcodes and the FASTA;
 *   startcum             (double) cumulative weights of the distance 1..smax of the R2 start from
 *                        the 3' end of the transcript; smax is its length;
 *   tso, tso.rate        (character, double) template-switch oligo and the probability that a read
 *                        is a TSO read;
 *   tso.5prime           (double) share of TSO reads that start at the 5' end of the transcript;
 *   cycles               (integer) PCR cycles;
 *   eta, eta.a, eta.b    (double) mean PCR efficiency and Beta parameters (a = 0: fixed eta);
 *   pcr.err              (double) substitution probability per base per new copy;
 *   optical              (double) probability that a read pair is an optical copy;
 *   global, table        (logical) global rather than within-chunk read order; write the
 *                        molecule table;
 *   tmpdir               (character) directory for the temporary files of the global shuffle;
 *   illum                list(instrument, flowcell, index (character), run, lanes (integer));
 *                        names are always Illumina style;
 *   nthreads, level      (integer) requested threads (capped by sirat_threads) and gzip level;
 *   seed                 (double, length 2) the 64-bit seed as (hi, lo), see seed_from_r.
 * Output: list(reads.cell, obs.cell, opt.cell, reads.tx, obs.tx, opt.tx), integer vectors with one
 * entry per cell (.cell, in barcode order) or per transcript (.tx, in FASTA order): the read pairs,
 * the molecules with at least one read pair, and the read pairs that are optical copies.
 * Side effect: writes the FASTQ files (and the molecule table) under prefix. The barcode pointer
 * array is the only native allocation besides the profile and the FASTA; the body simcells_body
 * runs under run_held, which frees all three in every case.
 */
static SEXP simcells_body(void *data)
{
	sirat_call *cl = data;
	SEXP args = cl->in[0];
	sirat_fasta *fa = &cl->h.fa;
	sirat_qprofile *qp = &cl->h.qp;
	sirat_read_opts opt;
	sirat_cell_opts co;
	char msg[SIRAT_MSG_LEN];
	SEXP qprof = el(args, "qprof");
	SEXP bc = el(args, "barcodes");
	const char *file = CHAR(STRING_ELT(el(args, "file"), 0));
	const char *prefix = CHAR(STRING_ELT(el(args, "prefix"), 0));
	int simplify = asLogical(el(args, "simplify"));
	uint64_t seed = seed_from_r(el(args, "seed"));
	SEXP out;
	SEXP names;
	SEXP rc;
	SEXP oc;
	SEXP pc;
	SEXP rt;
	SEXP ot;
	SEXP pt;
	int bad;
	int k;

	/* unpack everything before any native allocation, so that an error leaks nothing */
	unpack_cell_opts(args, &opt, &co);

	/* native allocations: quality profile (its lookups come first), barcode pointers, FASTA; run_held
	   frees them after the body, also on an error */
	if (!isNull(qprof))
	{
		qprofile_build(qp, qprof);
		opt.qp = qp;
	}
	cl->h.bcs = R_Calloc(co.ncell, const char *);
	for (k = 0; k < co.ncell; k++)
	{
		cl->h.bcs[k] = CHAR(STRING_ELT(bc, k));
	}
	co.barcode = cl->h.bcs;
	if (sirat_fasta_read(file, simplify, fa, msg))
	{
		error("%s", msg);
	}
	for (k = 0; k < (int)co.nmol; k++)
	{
		if (co.mtx[k] < 0 || co.mtx[k] >= fa->n || co.mcell[k] < 0 || co.mcell[k] >= co.ncell)
		{
			error("internal error: a molecule refers to a transcript or cell outside the input");
		}
	}

	out = PROTECT(allocVector(VECSXP, 6));
	names = PROTECT(allocVector(STRSXP, 6));
	rc = PROTECT(allocVector(INTSXP, co.ncell));
	oc = PROTECT(allocVector(INTSXP, co.ncell));
	pc = PROTECT(allocVector(INTSXP, co.ncell));
	rt = PROTECT(allocVector(INTSXP, fa->n));
	ot = PROTECT(allocVector(INTSXP, fa->n));
	pt = PROTECT(allocVector(INTSXP, fa->n));
	for (k = 0; k < co.ncell; k++)
	{
		INTEGER(rc)[k] = 0;
		INTEGER(oc)[k] = 0;
		INTEGER(pc)[k] = 0;
	}
	for (k = 0; k < fa->n; k++)
	{
		INTEGER(rt)[k] = 0;
		INTEGER(ot)[k] = 0;
		INTEGER(pt)[k] = 0;
	}
	bad = sirat_simcells(fa, &opt, &co, prefix, seed, INTEGER(rc), INTEGER(oc), INTEGER(pc), INTEGER(rt), INTEGER(ot), INTEGER(pt), msg);
	if (bad)
	{
		error("%s", msg);
	}
	SET_VECTOR_ELT(out, 0, rc);
	SET_STRING_ELT(names, 0, mkChar("reads.cell"));
	SET_VECTOR_ELT(out, 1, oc);
	SET_STRING_ELT(names, 1, mkChar("obs.cell"));
	SET_VECTOR_ELT(out, 2, pc);
	SET_STRING_ELT(names, 2, mkChar("opt.cell"));
	SET_VECTOR_ELT(out, 3, rt);
	SET_STRING_ELT(names, 3, mkChar("reads.tx"));
	SET_VECTOR_ELT(out, 4, ot);
	SET_STRING_ELT(names, 4, mkChar("obs.tx"));
	SET_VECTOR_ELT(out, 5, pt);
	SET_STRING_ELT(names, 5, mkChar("opt.tx"));
	setAttrib(out, R_NamesSymbol, names);
	UNPROTECT(8);
	return out;
}

SEXP C_simCells(SEXP args)
{
	sirat_call cl;
	new_call(&cl, args, R_NilValue);
	return run_held(simcells_body, &cl);
}

/*
 * C_pcrCopies -- simulate the PCR copy numbers of n independent molecules.
 * Input: cycles (integer) c; eta (double) the fixed efficiency, used when a <= 0; a, b (double)
 * Beta parameters of a per-molecule efficiency, used when a > 0; seed2 (double, length 2) the seed
 * as (hi, lo), see seed_from_r; n (integer) the number of molecules.
 * Output: a double vector of n copy numbers X. Model (sirat_pcr_copies): a molecule draws its
 * efficiency e (eta, or e ~ Beta(a, b)) and starts as X_0 = 1; in each cycle every copy is
 * duplicated independently with probability e, X_(k+1) = X_k + Binomial(X_k, e), and X = X_c.
 * Purpose: the R duplication-rate solver uses these draws (with a fixed seed, so its answer does
 * not depend on R's generator) to estimate the distribution of X, and from it the expected number
 * of distinct molecules seen among N read pairs drawn from a library of C molecules,
 *   E(D) ~= C * E[1 - exp(-N X / (C E(X)))]
 * (a molecule with X copies is hit by a Poisson number of reads with mean N X / (C E(X))); it
 * then solves 1 - E(D) / N = target duplication rate for the library complexity C.
 */
SEXP C_pcrCopies(SEXP cycles, SEXP eta, SEXP a, SEXP b, SEXP seed2, SEXP n)
{
	SEXP out = PROTECT(allocVector(REALSXP, asInteger(n)));
	sirat_pcr_copies(asInteger(cycles), asReal(eta), asReal(a), asReal(b), seed_from_r(seed2), REAL(out), asInteger(n));
	UNPROTECT(1);
	return out;
}

/*
 * C_bandSum -- R interface of band_sum().
 * Input: g (double) the density on the grid; start and len (integer) one band per count, start 0-based;
 * w (double) the concatenated band weights.
 * Output: a double vector of length(start), the probability of each count.
 */
SEXP C_bandSum(SEXP g, SEXP start, SEXP len, SEXP w)
{
	int K = LENGTH(start);
	SEXP p = PROTECT(allocVector(REALSXP, K));
	band_sum(REAL(g), INTEGER(start), INTEGER(len), REAL(w), K, REAL(p));
	UNPROTECT(1);
	return p;
}
