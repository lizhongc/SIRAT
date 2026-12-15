/*
 * SIRAT.h -- shared types and prototypes of the SIRAT C code.
 *
 * The kernel files are plain C and use no SEXP. By stage of the simulation model:
 *   base             xoshiro.c (random streams), util.c (buffer growth), engine.c (threads, chunks,
 *                    ordered parallel batches), rdist.c (distributions)
 *   input            fasta.c (transcript or genome sequences)
 *   fragment source  fragment.c (bulk RNA-seq sampler), atac.c (ATAC-seq source)
 *   library          pcr.c (PCR copies and errors), library.c (molecules, read split, entries)
 *   sequencer        sequencer.c (qualities, errors, read-through)
 *   output           fastq.c (names, records, gzip members), bucket.c (global read order)
 *   engines          reads.c (bulk, every pair its own fragment), molecules.c (bulk and ATAC
 *                    with a finite library), cells.c (droplet single-cell)
 *   other            abundance.c (abundance models)
 * The sections below follow the files in dependency order. The .Call entry points live in
 * R_exports.c and are registered in init.c; R_exports.c also gives the kernels sirat_interrupted.
 */

#ifndef SIRAT_H
#define SIRAT_H

#include <stdint.h>
#include <stddef.h>
#include <stdio.h>

/* Size of the message buffer used to return error text from kernels. */
#define SIRAT_MSG_LEN 1024

/* Fragments per chunk. Chunk c always uses random stream c, so the output depends on this
   constant but never on the number of threads. Changing it changes the output. */
#define SIRAT_CHUNK 16384

/* ------------------------------------------------------------------ xoshiro.c */

typedef struct
{
	uint64_t s[4];          /* xoshiro256** state, never all zero */
} sirat_xo;

void sirat_xo_seed(sirat_xo *, uint64_t);
uint64_t sirat_xo_next(sirat_xo *);
void sirat_xo_jump(sirat_xo *);
double sirat_xo_unif(sirat_xo *);
uint32_t sirat_xo_below(sirat_xo *, uint32_t);
int sirat_xo_bit(sirat_xo *);

/* ------------------------------------------------------------------ util.c */

int sirat_grow(void **, int *, int, size_t);
int sirat_grow_bytes(unsigned char **, size_t *, size_t);

/* ------------------------------------------------------------------ engine.c */

/* work(ctx, slot, item): process one item in a workspace slot (run in parallel);
   drain(ctx, slot, msg): serial, in item order: check the slot and write its output; 0, or 1 with msg */
typedef void (*sirat_work_fn)(void *, int, long long);
typedef int (*sirat_drain_fn)(void *, int, char *);

int sirat_threads(int);
void sirat_make_streams(sirat_xo *, long long, uint64_t);
void sirat_chunk_range(long long, uint64_t, uint64_t, uint64_t *, uint64_t *);
int sirat_run_batches(long long, int, sirat_work_fn, sirat_drain_fn, void *, char *);
void sirat_run_dynamic(long long, int, sirat_work_fn, void *);

/* ------------------------------------------------------------------ R_exports.c */

int sirat_interrupted(void);

/* ------------------------------------------------------------------ rdist.c */

void sirat_rdist_init(void);
uint64_t sirat_rbinom(sirat_xo *, uint64_t, double);
double sirat_rnorm(sirat_xo *);
double sirat_rgamma(sirat_xo *, double);
double sirat_rbeta(sirat_xo *, double, double);

/* ------------------------------------------------------------------ fasta.c */

typedef struct
{
	char *buf;              /* line buffer, grown as needed */
	int cap;                /* allocated size of buf */
} sirat_line;

typedef struct
{
	int n;                  /* number of transcripts read */
	int cap;                /* allocated slots in the arrays below */
	char **name;            /* transcript names in FASTA order */
	char **seq;             /* upper-cased sequences */
	int *len;               /* sequence lengths */
	void *fp;               /* while reading: the open gzFile, NULL otherwise */
	sirat_line ln;          /* while reading: the line buffer */
	char *pend;             /* while reading: the sequence of the open transcript */
} sirat_fasta;

int sirat_read_line(void *, sirat_line *);
int sirat_fasta_read(const char *, int, sirat_fasta *, char *);
int sirat_fasta_headers(const char *, sirat_fasta *, char *);
void sirat_fasta_append(sirat_fasta *, sirat_fasta *);
void sirat_fasta_first(const sirat_fasta *, int *);
void sirat_fasta_free(sirat_fasta *);

/* ------------------------------------------------------------------ fragment.c */

typedef struct
{
	int n;                  /* slots: number of positive weights */
	double *prob;           /* probability of keeping slot j */
	int *alias;             /* alternative slot of slot j */
	int *idx;               /* original index of slot j */
} sirat_alias;

/* The fragment-length distribution and coverage biases of the bulk sampler (sirat_sampler_build). */
typedef struct
{
	int m;                  /* minimum fragment length */
	int M;                  /* maximum fragment length */
	double mu;              /* mean of the gamma fragment-length distribution before truncation */
	double sd;              /* its standard deviation */
	const double *wlen;     /* NULL for the gamma, or weights of the lengths m..M replacing it */
	double delta;           /* degradation rate per base; 0 = no degradation bias */
	const double *gcw;      /* NULL (no GC bias), or 21 positive GC weights at GC = 0, 0.05, ..., 1 */
} sirat_fragmodel;

typedef struct
{
	int m;                  /* minimum fragment length */
	int M;                  /* maximum fragment length */
	const int *len;         /* transcript lengths (not owned) */
	double *cum;            /* cum[k]: sum of fragment-length weights g(m)..g(m + k) */
	sirat_alias flen;       /* fragment length - m */
	sirat_alias tx;         /* transcript, weights e_i times effective length */
	double delta;           /* degradation rate per base; 0 = no degradation bias */
	int use_gc;             /* 1 if gcw holds a GC bias curve */
	double gcw[21];         /* GC weights at GC = 0, 0.05, ..., 1, maximum 1 */
	char *const *seq;       /* transcript sequences (not owned), for the GC of fragments */
	double *eff;            /* effective length of each transcript (owned) */
} sirat_sampler;

int sirat_alias_build(sirat_alias *, const double *, int);
int sirat_alias_draw(const sirat_alias *, sirat_xo *);
void sirat_alias_free(sirat_alias *);
int sirat_sampler_build(sirat_sampler *, const int *, const double *, int, const sirat_fragmodel *, char *const *, const int *, const double *, int, char *);
void sirat_sampler_free(sirat_sampler *);
void sirat_draw_fragment(const sirat_sampler *, sirat_xo *, int *, int *, int *);

/* A fragment source of the read engines. draw(sp, g, &seq, &flen, &s0, &src, &cls) returns a fragment
   as the FASTA record seq, its length and its 0-based start, together with its source src (the count
   slot, 0..nsrc - 1) and its class cls. simBulk uses sirat_draw_rna (src = seq, cls = 0, no truth
   fields); simATAC draws on genome records, with src a region, the background or chrM. */
typedef void (*sirat_draw_fn)(const void *, sirat_xo *, int *, int *, int *, int *, int *);

typedef struct
{
	sirat_draw_fn draw;     /* the fragment sampler */
	const void *sp;         /* its tables (not owned) */
	int nsrc;               /* count slots: per-source read and molecule counts */
	int maxlen;             /* longest fragment the sampler returns */
	const char *const *srcname; /* name of each source, printed with the class in the truth; NULL: neither */
} sirat_frags;

void sirat_draw_rna(const void *, sirat_xo *, int *, int *, int *, int *, int *);
double sirat_gc_weight(const double *, double);

/* ------------------------------------------------------------------ atac.c */

/* The presets of the ATAC-seq source (sirat_atac_init). */
typedef struct
{
	int lmin;               /* shortest fragment */
	int lmax;               /* longest fragment */
	const int *brk;         /* longest length of classes 1-3 */
	const double *lenw;     /* weights of the region fragment lengths lmin..lmax */
	const double *offw;     /* 4 x 500 weights of the midpoint offsets -249..250, class by class */
	const double *bglenw;   /* weights of the background fragment lengths lmin..lmax */
	const double *tn5;      /* 4 x 13 log2 Tn5 ratios (column d - 6 for offset d, rows A C G T) or NULL */
} sirat_atac_presets;

/* The ATAC-seq fragment source: genome, regions, presets, background intervals (sirat_atac_init),
   and the per-sample source shares, region weights and bounds (sirat_atac_sampler). */
typedef struct
{
	const sirat_fasta *fa;  /* genome records (not owned) */
	int K;                  /* number of regions */
	const int *chr;         /* 0-based record of each region (not owned) */
	const int *summit;      /* 1-based summit of each region (not owned) */
	int lmin;               /* shortest fragment */
	int lmax;               /* longest fragment */
	int brk[3];             /* longest length of classes 1-3 (nucleosome-free, mono, di); class 4 above */
	sirat_alias len[4];     /* region fragment length within each class, value L - lmin */
	sirat_alias off[4];     /* midpoint offset of each class, value D + 249 */
	sirat_alias bglen;      /* background fragment length, value L - lmin */
	double *r;              /* Tn5 ratios r[d * 4 + b] (offset d - 6, base A C G T = 0..3); NULL: none */
	double wmax;            /* largest Tn5 weight of one end over all sequences; 1 without Tn5 */
	int nint;               /* intervals: runs of A, C, G, T of at least lmin bases */
	int *irec;              /* record of each interval */
	int *istart;            /* 0-based first base */
	int *ilen;              /* length */
	int *imt;               /* 1 if the interval lies on chrM */
	sirat_alias bgint;      /* nuclear intervals, weights their lengths (n = 0: none) */
	sirat_alias mtint;      /* chrM intervals, weights their lengths (n = 0: none) */
	int mt;                 /* record of chrM (named chrM or MT), -1 if none */
	sirat_alias region;     /* regions, weights a*_ij abar_ij of the sample */
	sirat_alias cls;        /* class of a region fragment, proposal shares of the sample */
	double pimt;            /* share of chrM fragments */
	double pisig;           /* share of region fragments among the nuclear ones */
	const double *gcw;      /* GC weights at GC 0, 0.05, ..., 1, maximum 1 (not owned); NULL: none */
	const double *ml;       /* Tn5 bound of the left end of each region (not owned) */
	const double *mr;       /* Tn5 bound of the right end of each region (not owned) */
	const int *hasn;        /* 1 if the span of the region holds a base other than A, C, G, T */
} sirat_atac;

int sirat_atac_init(sirat_atac *, const sirat_fasta *, int, const int *, const int *, const sirat_atac_presets *, char *);
void sirat_atac_build(const sirat_atac *, int, int, uint64_t, int, double *, double *, double *, int *);
int sirat_atac_sampler(sirat_atac *, const double *, const double *, double, double, const double *, const double *, const double *, const int *, char *);
void sirat_atac_draw(const void *, sirat_xo *, int *, int *, int *, int *, int *);
void sirat_atac_free(sirat_atac *);

/* ------------------------------------------------------------------ sequencer.c */

#define SIRAT_MAXQ 64
#define SIRAT_MAXCLASS 16

/* A quality profile: each read falls into a quality class of its mate, R1 (mate 0) or R2 (mate 1),
   with a joint distribution of the two classes of a read pair; within a class, the quality states
   follow a first-order Markov chain. Error probabilities per cycle and state and a substitution
   matrix per mate. */
typedef struct
{
	int K;                          /* number of quality states */
	int T;                          /* cycles (longest read) */
	char sym[SIRAT_MAXQ];           /* quality character of each state */
	int lut[256];                   /* state of each character, -1 if none */
	double qval[SIRAT_MAXQ];        /* Phred value of each state */
	int C;                          /* number of quality classes per mate */
	double classcum[SIRAT_MAXCLASS * SIRAT_MAXCLASS];  /* cumulative joint class probabilities [c1 * C + c2] */
	double init[2][SIRAT_MAXCLASS][SIRAT_MAXQ];  /* cumulative initial distribution per mate and class */
	double *trans[2];               /* cumulative transitions [((c * (T - 1) + t) * K + from) * K + to] */
	double *err[2];                 /* error probability [t * K + state] */
	double subst[2][4][4];          /* cumulative substitution probabilities [true base][read base] */
} sirat_qprofile;

void sirat_revcomp(char *, int);
int sirat_base_index(char);
void sirat_qprofile_init(sirat_qprofile *, const char *, const int *, int, int, const double *, const double *const [2], const double *const [2], const double *const [2], const double *const [2]);
void sirat_qprofile_free(sirat_qprofile *);
int sirat_qual_class(const sirat_qprofile *, sirat_xo *);
void sirat_qual_draw(const sirat_qprofile *, int, int, int, char *, sirat_xo *);
void sirat_qual_fill(const sirat_qprofile *, int, int, int, char *, sirat_xo *);
void sirat_qual_errors(const sirat_qprofile *, int, char *, const char *, int, sirat_xo *);
void sirat_fill_readthrough(char *, int, const char *, int);
void sirat_seq_read(const sirat_qprofile *, int, int, char *, char *, int, sirat_xo *);

/* ------------------------------------------------------------------ reads.c */

typedef struct
{
	int read_length;        /* r, bases per read */
	int n_frag;             /* N, number of fragments */
	int truth;              /* write true positions into read names */
	double strandedness;    /* s in [-1, 1]: P(R1 sense) - P(R1 antisense) */
	const unsigned char *unstranded;  /* NULL, or per record 1 if its fragments take either strand
	                           whatever the strandedness (intergenic background: genomic DNA) */
	const sirat_qprofile *qp;  /* quality profile; NULL = no sequencing errors, all qualities H */
	int nthreads;           /* threads to use (already capped) */
	int level;              /* gzip compression level, 0-9 */
	int illumina;           /* 1: Illumina (Casava 1.8) read names, 0: @R<number> */
	const char *instrument; /* Illumina name fields (illumina = 1) */
	int run;
	const char *flowcell;
	const char *index;      /* sample index in the comment */
	int lanes;              /* lanes over which the read pairs are spread in order */
	double optical;         /* probability that a read pair is an optical copy of the previous one */
	const char *rt[2];      /* read-through of R1 and R2 after the insert (adapter, index, ...) */
	int rtlen[2];
	double dimer;           /* probability that a read pair is an adapter dimer (no insert) */
} sirat_read_opts;

int sirat_simreads(const sirat_fasta *, const sirat_frags *, const char *, const sirat_read_opts *, uint64_t, int *, int *, double *, char *);

/* ------------------------------------------------------------------ fastq.c */

/* Bytes of the name placeholder "@R" + 9 digits that every record carries until the global-order
   final pass renames it (bucket records are located by this length). */
#define SIRAT_PH_LEN 11

char *sirat_put_uint(char *, unsigned long long, int);
char *sirat_put_str(char *, const char *);
int sirat_lane(const sirat_read_opts *, unsigned long long);
char *sirat_put_illumina(char *, const sirat_read_opts *, unsigned long long);
char *sirat_put_illumina_comment(char *, const sirat_read_opts *, int);
int sirat_gz_member(void *, const char *, size_t, unsigned char *, size_t, size_t *);
char *sirat_put_placeholder(char *, unsigned long long);
char *sirat_put_readname(char *, const sirat_read_opts *, unsigned long long, int);

/* The truth of a read pair, written into its name or comment (sirat_put_name). */
typedef struct
{
	const char *tname;          /* transcript (or source record) name, "dimer" for an adapter dimer */
	int p1;                     /* 0-based lowest transcript positions of the insert of R1 and R2 */
	int p2;
	int flen;                   /* fragment length F (0 for a dimer) */
	const char *sname;          /* source name and fragment class (simATAC); NULL: not written */
	int fcls;
	int hasmol;                 /* 1: write the molecule number molid */
	unsigned long long molid;
	int optical;                /* 1: an optical copy (Illumina comment only) */
} sirat_truth;

void sirat_put_name(char *, char *, const sirat_read_opts *, unsigned long long, int, const sirat_truth *, const char *);
char *sirat_put_record(char *, const sirat_read_opts *, const char *, int, const char *, const char *, const char *, int);

/* Output streams of a workspace: R1, R2, I1 and the molecule table. */
#define SIRAT_NOUT 4

/* A gzip member segment: bytes [off, off + len) of a stream's gzip buffer belong to lane. */
typedef struct
{
	int lane;
	size_t off;
	size_t len;
} sirat_seg;

/* The output buffers of one workspace: per stream, the text not yet compressed and the gzip members
   made from it, each member recorded as a segment of the lane its records belong to. */
typedef struct
{
	char *raw[SIRAT_NOUT];          /* uncompressed text: FASTQ records or molecule-table lines */
	size_t rawlen[SIRAT_NOUT];
	size_t rawcap[SIRAT_NOUT];
	unsigned char *gz[SIRAT_NOUT];  /* gzip members, grown as needed */
	size_t gzlen[SIRAT_NOUT];
	size_t gzcap[SIRAT_NOUT];
	sirat_seg *seg[SIRAT_NOUT];     /* one segment per member, in order */
	int nseg[SIRAT_NOUT];
	int segcap[SIRAT_NOUT];
	int curlane;                    /* lane of the records in the text buffers (0 without lanes) */
	void *zs;                       /* z_stream (zlib.h is not included here) */
	int zs_ok;                      /* zs was initialised */
} sirat_fqbuf;

int sirat_fq_init(sirat_fqbuf *, int, const size_t *, int);
void sirat_fq_free(sirat_fqbuf *);
void sirat_fq_reset(sirat_fqbuf *);
int sirat_fq_flush(sirat_fqbuf *, int);
int sirat_fq_flush_reads(sirat_fqbuf *);
int sirat_fq_write(const sirat_fqbuf *, int, int, FILE ***, char *);

/* ------------------------------------------------------------------ pcr.c */

/* A sequence type: copies of a molecule that carry the same PCR substitutions. */
typedef struct
{
	uint64_t count;         /* copies of this type */
	int mut0;               /* first mutation in the pool */
	int nmut;               /* number of mutations */
} sirat_type;

/* A PCR substitution: position in the template (UMI first, then the sequence), and the new base. */
typedef struct
{
	int pos;
	char base;
} sirat_mut;

/* Pool of the sequence types and mutations of the molecules of a chunk (zeroed to start). */
typedef struct
{
	sirat_type *types;
	int ntypes;
	int tcap;
	sirat_mut *muts;
	int nmut;
	int mcap;
} sirat_pool;

int sirat_pcr_types(sirat_pool *, int, double, double, const char *, int, const char *, int, sirat_xo *, int *, int *, uint64_t *);
int sirat_pcr_pick(const sirat_pool *, int, int, uint64_t, sirat_xo *);
void sirat_pool_free(sirat_pool *);
void sirat_pool_reset(sirat_pool *);
int sirat_pool_copy(sirat_pool *, const sirat_pool *, int);
void sirat_pcr_copies(int, double, double, double, uint64_t, double *, int);

/* ------------------------------------------------------------------ library.c */

/* One library molecule of a chunk (unique molecule before PCR) with its PCR outcome and its reads.
   tx .. is3 are set by bulk runs only (droplet molecules are given by cell and transcript). */
typedef struct
{
	int tx;                     /* 0-based transcript (sequence record) */
	int src;                    /* source of the fragment (count slot) */
	int cls;                    /* class of the fragment */
	int flen;                   /* fragment length */
	int s0;                     /* 0-based fragment start on the transcript */
	int is3;                    /* 1: R1 is the reverse complement of the fragment 3' end; 0: R1 is
	                               the fragment 5' end; -1: unmarked, orientation drawn per read */
	char umi[33];               /* true UMI (u bases, before PCR and sequencing errors) */
	double eta;                 /* PCR efficiency eta_j of this molecule */
	uint64_t copies;            /* copies after PCR (X_j) */
	int t0;                     /* first sequence type in the workspace pool */
	int nt;                     /* number of sequence types */
	uint64_t reads;             /* read pairs drawn from this molecule (r_j) */
	uint64_t optical;           /* of these, optical copies of the previous cluster */
} sirat_mol;

/* A read pair of a chunk, in output order: its molecule (index in the chunk) and sequence type. */
typedef struct
{
	unsigned int mol;           /* molecule, index into the chunk's molecules */
	unsigned int type;          /* index of its sequence type in the pool */
	unsigned int optical;       /* 1: optical copy of the previous read pair */
	unsigned int dimer;         /* 1: adapter dimer (no insert) */
} sirat_entry;

/* The library chunks of a molecule-based run: per-chunk streams and read split. */
typedef struct
{
	uint64_t mchunk;            /* molecules per chunk */
	long long nchunk;
	sirat_xo *molst;            /* molecule stream of each chunk */
	sirat_xo *rdst;             /* read stream of each chunk */
	double *S;                  /* S_c, copy total of each chunk (pass 1) */
	uint64_t *Nc;               /* N_c, read pairs of each chunk (split of N) */
	uint64_t *off;              /* first 0-based read number of each chunk, N_0 + ... + N_{c-1} */
} sirat_chunks;

uint64_t sirat_lib_mchunk(uint64_t, uint64_t);
void sirat_chunks_alloc(sirat_chunks *, uint64_t);
void sirat_chunks_free(sirat_chunks *);
void sirat_lib_split(long long, const double *, uint64_t *, uint64_t *, uint64_t, uint64_t, int);
void sirat_lib_reads(sirat_mol *, uint64_t, uint64_t, double, sirat_xo *);
int sirat_lib_pick(const sirat_mol *, unsigned int, const sirat_pool *, sirat_pool *, sirat_entry *, sirat_xo *);
void sirat_lib_shuffle(sirat_entry *, uint64_t, sirat_xo *);
void sirat_lib_dimers_optical(sirat_mol *, uint64_t, sirat_entry *, uint64_t, double, double, sirat_xo *, double *);

/* ------------------------------------------------------------------ bucket.c */

/* Read pairs per bucket of the global read order (sets the number of buckets, at most 512). */
#define SIRAT_BUCKET (1 << 18)

/* A bucket of the global read order loaded from its file. */
typedef struct
{
	unsigned char *buf;     /* the records as appended */
	size_t size;
	size_t n;               /* read pairs */
	size_t *offs;           /* offset of each read pair in buf */
	size_t *unit;           /* read pairs that start a unit (a read pair and its optical copies); unit[nu] = n */
	size_t nu;
	size_t *ord;            /* offsets of the read pairs in output order */
} sirat_bucket;

int sirat_bucket_count(uint64_t);
int sirat_bucket_open(const char *, const void *, int, char **, FILE **, char *);
int sirat_bucket_closefiles(int, FILE **, char *);
void sirat_bucket_close(int, char **, FILE **);
int sirat_bucket_append(unsigned char **, size_t *, size_t *, char *const [3], size_t [3], int);
int sirat_bucket_flush(int, unsigned char **, size_t *, FILE **, char *);
int sirat_bucket_load(const char *, sirat_bucket *, char *);
int sirat_bucket_order(sirat_bucket *, sirat_xo *, char *);
const unsigned char *sirat_bucket_pair(const sirat_bucket *, size_t, uint32_t [3]);
void sirat_bucket_free(sirat_bucket *);
int sirat_bucket_copy(sirat_fqbuf *, const sirat_read_opts *, const sirat_bucket *, size_t, size_t, uint64_t, int);
int sirat_bucket_final(int, char **, uint64_t, int, sirat_work_fn, sirat_drain_fn, void *, const sirat_bucket **, uint64_t *, char *);

/* ------------------------------------------------------------------ molecules.c */

/* Placement of the UMI in the output. */
#define SIRAT_UMI_I1 0          /* separate index read file _I1.fastq.gz */
#define SIRAT_UMI_R1 1          /* inline at the start of R1, followed by the spacer */
#define SIRAT_UMI_R2 2          /* inline at the start of R2, followed by the spacer */
#define SIRAT_UMI_HEADER 3      /* appended to the read name as _<UMI> */

typedef struct
{
	double complexity;      /* C, unique molecules; 0 = every read pair is its own molecule */
	int cycles;             /* PCR cycles c */
	double eta;             /* mean PCR efficiency */
	double eta_a;           /* Beta(a, b) parameters of the efficiency; a = 0 means fixed eta */
	double eta_b;
	double pcr_err;         /* substitution probability per base per new copy */
	int umi_len;            /* UMI length u; 0 = no UMI */
	int umi_loc;            /* SIRAT_UMI_* */
	const char *spacer;     /* bases written after an inline UMI */
	int spacer_len;
	int shuffle_global;     /* 0 = shuffle reads within chunks, 1 = global shuffle */
	int truth_table;        /* write <prefix>_molecules.tsv.gz */
	const char *tmpdir;     /* directory for the temporary bucket files of the global shuffle */
} sirat_mol_opts;

int sirat_simreads_mol(const sirat_fasta *, const sirat_frags *, const char *, const sirat_read_opts *, const sirat_mol_opts *, uint64_t, int *, int *, int *, int *, double *, char *);

/* ------------------------------------------------------------------ cells.c */

/* Droplet single-cell options: molecules given per (cell, transcript), a 3'-anchored cDNA read. */
typedef struct
{
	int ncell;              /* cells (barcodes) */
	const char *const *barcode;  /* cell barcodes, bc_len characters each */
	int bc_len;
	int umi_len;            /* UMI length u, after the barcode in R1 */
	int r1_len;             /* length of R1: barcode, UMI, then poly-T */
	int r2_len;             /* cDNA read length */
	int index_len;          /* sample index read length (0: no I1 file); sequence opt->index */
	uint64_t nmol;          /* molecules */
	const int *mcell;       /* per molecule: 0-based cell */
	const int *mtx;         /* per molecule: 0-based transcript */
	const double *startcum; /* cumulative weights of the R2 start distance 1..smax from the 3' end */
	int smax;
	const char *tso;        /* template-switch oligo of a TSO read */
	int tso_len;
	double tso_rate;        /* probability that a read is a TSO read */
	double tso_5prime;      /* share of TSO reads that start at the transcript's 5' end (full-length cDNA); the
	                           others start s bases from the 3' end, s drawn as for 3'-anchored reads */
	int cycles;             /* PCR cycles */
	double eta;             /* mean efficiency */
	double eta_a;           /* Beta(a, b) parameters; a = 0 means fixed eta */
	double eta_b;
	double pcr_err;         /* substitution probability per base per new copy */
	int shuffle_global;     /* 0 = shuffle reads within chunks, 1 = global shuffle */
	int truth_table;        /* write <prefix>_molecules.tsv.gz */
	const char *tmpdir;     /* directory for the temporary bucket files of the global shuffle */
} sirat_cell_opts;

int sirat_simcells(const sirat_fasta *, const sirat_read_opts *, const sirat_cell_opts *, const char *, uint64_t, int *, int *, int *, int *, int *, int *, char *);

/* ------------------------------------------------------------------ abundance.c */

/* Kernel of the abundance models of makeBaseline() (R/abundanceModels.R). */
void band_sum(const double *, const int *, const int *, const double *, int, double *);

#endif
