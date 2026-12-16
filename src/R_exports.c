#include <stdio.h>
#include <string.h>
#include <R.h>
#include <Rinternals.h>
#include "SIRAT.h"

static uint64_t seed_from_r(SEXP seed2)
{
	uint64_t hi = (uint64_t)REAL(seed2)[0];
	uint64_t lo = (uint64_t)REAL(seed2)[1];
	return (hi << 32) | lo;
}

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

typedef struct
{
	sirat_fasta fa;
	sirat_fasta bg;
	sirat_sampler sp;
	sirat_qprofile qp;
	const char **bcs;
	sirat_atac atac;
} sirat_held;

typedef struct
{
	SEXP in[2];
	sirat_held h;
} sirat_call;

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

static SEXP run_held(SEXP (*body)(void *), sirat_call *cl)
{
	SEXP cont = PROTECT(R_MakeUnwindCont());
	SEXP out = R_UnwindProtect(body, cl, held_free, &cl->h, cont);
	UNPROTECT(1);
	return out;
}

static void check_interrupt(void *data)
{
	(void)data;
	R_CheckUserInterrupt();
}

int sirat_interrupted(void)
{
	return R_ToplevelExec(check_interrupt, NULL) == FALSE;
}

static void new_call(sirat_call *cl, SEXP a, SEXP b)
{
	memset(cl, 0, sizeof(sirat_call));
	cl->in[0] = a;
	cl->in[1] = b;
}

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

static void qprofile_build(sirat_qprofile *p, SEXP x)
{
	const double *in[2] = {REAL(el(x, "init1")), REAL(el(x, "init2"))};
	const double *tr[2] = {REAL(el(x, "trans1")), REAL(el(x, "trans2"))};
	const double *er[2] = {REAL(el(x, "error1")), REAL(el(x, "error2"))};
	const double *su[2] = {REAL(el(x, "subst1")), REAL(el(x, "subst2"))};
	SEXP cp = el(x, "classprob");
	sirat_qprofile_init(p, CHAR(STRING_ELT(el(x, "symbols"), 0)), INTEGER(el(x, "quality")), asInteger(el(x, "length")), nrows(cp), REAL(cp), in, tr, er, su);
}

static void unpack_illumina(SEXP illum, sirat_read_opts *opt)
{
	opt->illumina = 1;
	opt->instrument = CHAR(STRING_ELT(el(illum, "instrument"), 0));
	opt->run = asInteger(el(illum, "run"));
	opt->flowcell = CHAR(STRING_ELT(el(illum, "flowcell"), 0));
	opt->index = CHAR(STRING_ELT(el(illum, "index"), 0));
	opt->lanes = asInteger(el(illum, "lanes"));
}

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

	unpack_opts(args, &opt, &mo);
	fm.m = asInteger(el(args, "fmin"));
	fm.M = asInteger(el(args, "fmax"));
	fm.mu = asReal(el(args, "fmean"));
	fm.sd = asReal(el(args, "fsd"));
	fm.wlen = isNull(wlen) ? NULL : REAL(wlen);
	fm.delta = asReal(el(args, "degr"));
	fm.gcw = isNull(gcw) ? NULL : REAL(gcw);
	if (!isNull(wlen) && LENGTH(wlen) != fm.M - fm.m + 1)
	{
		error("the fragment-length weights must cover fragment.length.min to fragment.length.max");
	}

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

	unpack_cell_opts(args, &opt, &co);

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

SEXP C_pcrCopies(SEXP cycles, SEXP eta, SEXP a, SEXP b, SEXP seed2, SEXP n)
{
	SEXP out = PROTECT(allocVector(REALSXP, asInteger(n)));
	sirat_pcr_copies(asInteger(cycles), asReal(eta), asReal(a), asReal(b), seed_from_r(seed2), REAL(out), asInteger(n));
	UNPROTECT(1);
	return out;
}

SEXP C_bandSum(SEXP g, SEXP start, SEXP len, SEXP w)
{
	int K = LENGTH(start);
	SEXP p = PROTECT(allocVector(REALSXP, K));
	band_sum(REAL(g), INTEGER(start), INTEGER(len), REAL(w), K, REAL(p));
	UNPROTECT(1);
	return p;
}
