#ifndef SIRAT_H
#define SIRAT_H

#include <stdint.h>
#include <stddef.h>
#include <stdio.h>

#define SIRAT_MSG_LEN 1024

#define SIRAT_CHUNK 16384

typedef struct
{
	uint64_t s[4];
} sirat_xo;

void sirat_xo_seed(sirat_xo *, uint64_t);
uint64_t sirat_xo_next(sirat_xo *);
void sirat_xo_jump(sirat_xo *);
double sirat_xo_unif(sirat_xo *);
uint32_t sirat_xo_below(sirat_xo *, uint32_t);
int sirat_xo_bit(sirat_xo *);

int sirat_grow(void **, int *, int, size_t);
int sirat_grow_bytes(unsigned char **, size_t *, size_t);
FILE *sirat_part_open(const char *, char *);
int sirat_part_publish(const char *, char *);
void sirat_part_remove(const char *);

typedef void (*sirat_work_fn)(void *, int, long long);
typedef int (*sirat_drain_fn)(void *, int, char *);

int sirat_threads(int);
void sirat_make_streams(sirat_xo *, long long, uint64_t);
void sirat_chunk_range(long long, uint64_t, uint64_t, uint64_t *, uint64_t *);
int sirat_run_batches(long long, int, sirat_work_fn, sirat_drain_fn, void *, char *);
void sirat_run_dynamic(long long, int, sirat_work_fn, void *);

int sirat_interrupted(void);

void sirat_rdist_init(void);
uint64_t sirat_rbinom(sirat_xo *, uint64_t, double);
double sirat_rnorm(sirat_xo *);
double sirat_rgamma(sirat_xo *, double);
double sirat_rbeta(sirat_xo *, double, double);

typedef struct
{
	char *buf;
	int cap;
} sirat_line;

typedef struct
{
	int n;
	int cap;
	char **name;
	char **seq;
	int *len;
	void *fp;
	sirat_line ln;
	char *pend;
} sirat_fasta;

int sirat_read_line(void *, sirat_line *);
int sirat_fasta_read(const char *, int, sirat_fasta *, char *);
int sirat_fasta_headers(const char *, sirat_fasta *, char *);
void sirat_fasta_append(sirat_fasta *, sirat_fasta *);
void sirat_fasta_first(const sirat_fasta *, int *);
void sirat_fasta_free(sirat_fasta *);

typedef struct
{
	int n;
	double *prob;
	int *alias;
	int *idx;
} sirat_alias;

typedef struct
{
	int m;
	int M;
	double mu;
	double sd;
	const double *wlen;
	double delta;
	const double *gcw;
} sirat_fragmodel;

typedef struct
{
	int m;
	int M;
	const int *len;
	double *cum;
	sirat_alias flen;
	sirat_alias tx;
	double delta;
	int use_gc;
	double gcw[21];
	char *const *seq;
	double *eff;
} sirat_sampler;

int sirat_alias_build(sirat_alias *, const double *, int);
int sirat_alias_draw(const sirat_alias *, sirat_xo *);
void sirat_alias_free(sirat_alias *);
int sirat_sampler_build(sirat_sampler *, const int *, const double *, int, const sirat_fragmodel *, char *const *, const int *, const double *, int, char *);
void sirat_sampler_free(sirat_sampler *);
void sirat_draw_fragment(const sirat_sampler *, sirat_xo *, int *, int *, int *);

typedef void (*sirat_draw_fn)(const void *, sirat_xo *, int *, int *, int *, int *, int *);

typedef struct
{
	sirat_draw_fn draw;
	const void *sp;
	int nsrc;
	int maxlen;
	const char *const *srcname;
} sirat_frags;

void sirat_draw_rna(const void *, sirat_xo *, int *, int *, int *, int *, int *);
double sirat_gc_weight(const double *, double);

typedef struct
{
	int lmin;
	int lmax;
	const int *brk;
	const double *lenw;
	const double *offw;
	const double *bglenw;
	const double *tn5;
} sirat_atac_presets;

typedef struct
{
	const sirat_fasta *fa;
	int K;
	const int *chr;
	const int *summit;
	int lmin;
	int lmax;
	int brk[3];
	sirat_alias len[4];
	sirat_alias off[4];
	sirat_alias bglen;
	double *r;
	double wmax;
	int nint;
	int *irec;
	int *istart;
	int *ilen;
	int *imt;
	sirat_alias bgint;
	sirat_alias mtint;
	int bgmax;
	int mtmax;
	int lpos;
	int mt;
	sirat_alias region;
	sirat_alias cls;
	double pimt;
	double pisig;
	const double *gcw;
	const double *ml;
	const double *mr;
	const int *hasn;
} sirat_atac;

int sirat_atac_init(sirat_atac *, const sirat_fasta *, int, const int *, const int *, const sirat_atac_presets *, char *);
void sirat_atac_build(const sirat_atac *, int, int, uint64_t, int, double *, double *, double *, int *);
void sirat_atac_bgtable(const sirat_atac *, int, uint64_t, double *);
int sirat_atac_sampler(sirat_atac *, const double *, const double *, double, double, const double *, const double *, const double *, const int *, char *);
void sirat_atac_draw(const void *, sirat_xo *, int *, int *, int *, int *, int *);
void sirat_atac_free(sirat_atac *);

#define SIRAT_MAXQ 64
#define SIRAT_MAXCLASS 16

typedef struct
{
	int K;
	int T;
	char sym[SIRAT_MAXQ];
	int lut[256];
	double qval[SIRAT_MAXQ];
	int C;
	double classcum[SIRAT_MAXCLASS * SIRAT_MAXCLASS];
	double init[2][SIRAT_MAXCLASS][SIRAT_MAXQ];
	double *trans[2];
	double *err[2];
	double subst[2][4][4];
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

typedef struct
{
	int read_length;
	int n_frag;
	int truth;
	double strandedness;
	const unsigned char *unstranded;
	const sirat_qprofile *qp;
	int nthreads;
	int level;
	int illumina;
	const char *instrument;
	int run;
	const char *flowcell;
	const char *index;
	int lanes;
	double optical;
	const char *rt[2];
	int rtlen[2];
	double dimer;
} sirat_read_opts;

int sirat_simreads(const sirat_fasta *, const sirat_frags *, const char *, const sirat_read_opts *, uint64_t, int *, int *, double *, char *);

#define SIRAT_PH_LEN 11

char *sirat_put_uint(char *, unsigned long long, int);
char *sirat_put_str(char *, const char *);
int sirat_lane(const sirat_read_opts *, unsigned long long);
char *sirat_put_illumina(char *, const sirat_read_opts *, unsigned long long);
char *sirat_put_illumina_comment(char *, const sirat_read_opts *, int);
int sirat_gz_member(void *, const char *, size_t, unsigned char *, size_t, size_t *);
char *sirat_put_placeholder(char *, unsigned long long);
char *sirat_put_readname(char *, const sirat_read_opts *, unsigned long long, int);

typedef struct
{
	const char *tname;
	int p1;
	int p2;
	int flen;
	const char *sname;
	int fcls;
	int hasmol;
	unsigned long long molid;
	int optical;
} sirat_truth;

void sirat_put_name(char *, char *, const sirat_read_opts *, unsigned long long, int, const sirat_truth *, const char *);
char *sirat_put_record(char *, const sirat_read_opts *, const char *, int, const char *, const char *, const char *, int);

#define SIRAT_NOUT 4

typedef struct
{
	int lane;
	size_t off;
	size_t len;
} sirat_seg;

typedef struct
{
	char *raw[SIRAT_NOUT];
	size_t rawlen[SIRAT_NOUT];
	size_t rawcap[SIRAT_NOUT];
	unsigned char *gz[SIRAT_NOUT];
	size_t gzlen[SIRAT_NOUT];
	size_t gzcap[SIRAT_NOUT];
	sirat_seg *seg[SIRAT_NOUT];
	int nseg[SIRAT_NOUT];
	int segcap[SIRAT_NOUT];
	int curlane;
	void *zs;
	int zs_ok;
} sirat_fqbuf;

int sirat_fq_init(sirat_fqbuf *, int, const size_t *, int);
void sirat_fq_free(sirat_fqbuf *);
void sirat_fq_reset(sirat_fqbuf *);
int sirat_fq_flush(sirat_fqbuf *, int);
int sirat_fq_flush_reads(sirat_fqbuf *);
int sirat_fq_write(const sirat_fqbuf *, int, int, FILE ***, char *);

typedef struct
{
	uint64_t count;
	int mut0;
	int nmut;
} sirat_type;

typedef struct
{
	int pos;
	char base;
} sirat_mut;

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

typedef struct
{
	int tx;
	int src;
	int cls;
	int flen;
	int s0;
	int is3;
	char umi[33];
	double eta;
	uint64_t copies;
	int t0;
	int nt;
	uint64_t reads;
	uint64_t optical;
} sirat_mol;

typedef struct
{
	unsigned int mol;
	unsigned int type;
	unsigned int optical;
	unsigned int dimer;
} sirat_entry;

typedef struct
{
	uint64_t mchunk;
	long long nchunk;
	sirat_xo *molst;
	sirat_xo *rdst;
	double *S;
	uint64_t *Nc;
	uint64_t *off;
} sirat_chunks;

uint64_t sirat_lib_mchunk(uint64_t, uint64_t);
void sirat_chunks_alloc(sirat_chunks *, uint64_t);
void sirat_chunks_free(sirat_chunks *);
void sirat_lib_split(long long, const double *, uint64_t *, uint64_t *, uint64_t, uint64_t, int);
void sirat_lib_reads(sirat_mol *, uint64_t, uint64_t, double, sirat_xo *);
int sirat_lib_pick(const sirat_mol *, unsigned int, const sirat_pool *, sirat_pool *, sirat_entry *, sirat_xo *);
void sirat_lib_shuffle(sirat_entry *, uint64_t, sirat_xo *);
void sirat_lib_dimers_optical(sirat_mol *, uint64_t, sirat_entry *, uint64_t, double, double, sirat_xo *, double *);

#define SIRAT_BUCKET (1 << 18)

typedef struct
{
	unsigned char *buf;
	size_t size;
	size_t n;
	size_t *offs;
	size_t *unit;
	size_t nu;
	size_t *ord;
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

#define SIRAT_UMI_I1 0
#define SIRAT_UMI_R1 1
#define SIRAT_UMI_R2 2
#define SIRAT_UMI_HEADER 3

typedef struct
{
	double complexity;
	int cycles;
	double eta;
	double eta_a;
	double eta_b;
	double pcr_err;
	int umi_len;
	int umi_loc;
	const char *spacer;
	int spacer_len;
	int shuffle_global;
	int truth_table;
	const char *tmpdir;
} sirat_mol_opts;

int sirat_simreads_mol(const sirat_fasta *, const sirat_frags *, const char *, const sirat_read_opts *, const sirat_mol_opts *, uint64_t, int *, int *, int *, int *, double *, char *);

typedef struct
{
	int ncell;
	const char *const *barcode;
	int bc_len;
	int umi_len;
	int r1_len;
	int r2_len;
	int index_len;
	uint64_t nmol;
	const int *mcell;
	const int *mtx;
	const double *startcum;
	int smax;
	const char *tso;
	int tso_len;
	double tso_rate;
	double tso_5prime;
	int cycles;
	double eta;
	double eta_a;
	double eta_b;
	double pcr_err;
	int shuffle_global;
	int truth_table;
	const char *tmpdir;
} sirat_cell_opts;

int sirat_simcells(const sirat_fasta *, const sirat_read_opts *, const sirat_cell_opts *, const char *, uint64_t, int *, int *, int *, int *, int *, int *, char *);

void band_sum(const double *, const int *, const int *, const double *, int, double *);

#endif
