/*
 * bam-vaf-counter: Count variant allele frequencies directly from BAM positions
 *
 * This program reads aligned sequencing data from BAM/CRAM files and calculates
 * VAF by directly examining bases at SNP positions, without k-mer extraction.
 *
 * Indexed mode (a .bai/.csi index is present):
 *   SNPs are sorted by (contig, position) and split into chunks of nearby SNPs
 *   on one contig. Chunks are processed in parallel; every thread has its own
 *   file handle and uses a multi-region iterator, which seeks only to the index
 *   bins covering the chunk's SNPs and returns each overlapping read once.
 *   Each SNP belongs to exactly one chunk, so counts need no locking.
 *
 * Sequential mode (no index):
 *   The whole file is streamed with multithreaded BGZF decompression; SNPs
 *   overlapped by a read are found by binary search.
 *
 * In both modes each read's CIGAR is walked once, handling all SNPs it covers.
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include "ketopt.h"
#include "kthread.h"

#include "htslib/htslib/sam.h"
#include "htslib/htslib/hts.h"

#define CHUNK_MAX_SITES 64    // max SNPs per parallel work unit; small for many concurrent reads on network storage

typedef struct {
	char chr[256];
	int pos;  // 0-based position
	char rsid[256];
	char ref;
	char alt;
	uint32_t ref_count;
	uint32_t alt_count;
} pattern_t;

typedef struct {
	int n, m;
	pattern_t *a;
} pattern_db_t;

// A SNP resolved against one BAM header
typedef struct {
	int tid;
	int pos;
	int idx;  // index into pattern_db_t
} site_t;

// Contiguous slice of sorted sites on one contig
typedef struct {
	int beg, end;  // [beg, end) into the sites array
} chunk_t;

// Load pattern file - simplified for position-based counting
pattern_db_t *load_patterns(const char *fn)
{
	FILE *fp;
	pattern_db_t *db;
	pattern_t pat;
	char ref_kmer[128], alt_kmer[128];
	int start, end;

	fp = fopen(fn, "r");
	if (!fp) return 0;

	db = (pattern_db_t*)calloc(1, sizeof(pattern_db_t));
	if (!db) {
		fclose(fp);
		return 0;
	}

	// Pattern file format: chr start end rsid ref alt ref_kmer alt_kmer
	// BED format: start is 0-based, end is 1-based (half-open interval [start, end))
	// The SNP position is at the 0-based 'start' coordinate
	while (fscanf(fp, "%255s%d%d%255s %c %c%127s%127s",
	              pat.chr, &start, &end, pat.rsid,
	              &pat.ref, &pat.alt, ref_kmer, alt_kmer) == 8) {
		if (db->n == db->m) {
			pattern_t *tmp;
			db->m = db->m ? db->m << 1 : 16;
			tmp = (pattern_t*)realloc(db->a, db->m * sizeof(pattern_t));
			if (!tmp) {
				fclose(fp);
				return db;
			}
			db->a = tmp;
		}
		pat.pos = start;
		pat.ref_count = 0;
		pat.alt_count = 0;
		db->a[db->n++] = pat;
	}

	fclose(fp);
	return db;
}

void pattern_db_destroy(pattern_db_t *db)
{
	if (db) {
		free(db->a);
		free(db);
	}
}

static int site_cmp(const void *a, const void *b)
{
	const site_t *x = (const site_t*)a, *y = (const site_t*)b;
	if (x->tid != y->tid) return x->tid < y->tid ? -1 : 1;
	if (x->pos != y->pos) return x->pos < y->pos ? -1 : 1;
	return x->idx - y->idx;
}

// Resolve patterns against a BAM header; returns sites sorted by (tid, pos)
static site_t *build_sites(const pattern_db_t *db, sam_hdr_t *hdr, int *n_sites)
{
	site_t *s = (site_t*)malloc((db->n > 0 ? db->n : 1) * sizeof(site_t));
	int i, n = 0, n_missing = 0;
	for (i = 0; i < db->n; ++i) {
		int tid = sam_hdr_name2tid(hdr, db->a[i].chr);
		if (tid < 0) {
			if (n_missing++ < 5)
				fprintf(stderr, "Warning: chromosome %s not found in BAM header\n", db->a[i].chr);
			continue;
		}
		s[n].tid = tid, s[n].pos = db->a[i].pos, s[n].idx = i;
		++n;
	}
	if (n_missing > 5)
		fprintf(stderr, "Warning: %d patterns in total are on chromosomes absent from the BAM header\n", n_missing);
	qsort(s, n, sizeof(site_t), site_cmp);
	*n_sites = n;
	return s;
}

// Split sorted sites into chunks: one contig per chunk, at most CHUNK_MAX_SITES sites
static chunk_t *build_chunks(const site_t *s, int n, int *n_chunks)
{
	chunk_t *c = (chunk_t*)malloc((n > 0 ? n : 1) * sizeof(chunk_t));
	int i, beg = 0, k = 0;
	for (i = 1; i <= n; ++i) {
		if (i == n || s[i].tid != s[beg].tid || i - beg >= CHUNK_MAX_SITES) {
			c[k].beg = beg, c[k].end = i;
			++k, beg = i;
		}
	}
	*n_chunks = k;
	return c;
}

// First site in s[0..n) with pos >= pos
static inline int lower_bound(const site_t *s, int n, int pos)
{
	int lo = 0, hi = n;
	while (lo < hi) {
		int mid = lo + ((hi - lo) >> 1);
		if (s[mid].pos < pos) lo = mid + 1;
		else hi = mid;
	}
	return lo;
}

// Walk the CIGAR once and count ref/alt bases for every site the read covers.
// s[0..n) are sites on the read's contig, sorted by position.
static void count_read(const bam1_t *b, const site_t *s, int n, pattern_t *pats)
{
	const uint32_t *cigar = bam_get_cigar(b);
	const uint8_t *seq = bam_get_seq(b);
	int64_t rpos = b->core.pos;
	int qpos = 0;
	uint32_t i;
	int k = lower_bound(s, n, (int)rpos);

	for (i = 0; i < b->core.n_cigar && k < n; ++i) {
		int op = bam_cigar_op(cigar[i]);
		int len = bam_cigar_oplen(cigar[i]);
		if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
			for (; k < n && s[k].pos < rpos + len; ++k) {
				pattern_t *p = &pats[s[k].idx];
				char base = seq_nt16_str[bam_seqi(seq, qpos + (s[k].pos - rpos))];
				uint32_t *cnt = base == p->ref ? &p->ref_count : base == p->alt ? &p->alt_count : 0;
				if (cnt) ++*cnt;
			}
			rpos += len, qpos += len;
		} else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) {
			qpos += len;
		} else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
			while (k < n && s[k].pos < rpos + len) ++k;  // no base at these sites
			rpos += len;
		}
	}
}

static inline int skip_read(const bam1_t *b)
{
	return (b->core.flag & (BAM_FUNMAP | BAM_FQCFAIL | BAM_FDUP)) || b->core.n_cigar == 0;
}

/*************************
 * Indexed parallel mode *
 *************************/

typedef struct {
	samFile *fp;
	sam_hdr_t *hdr;
	hts_idx_t *idx;
	bam1_t *b;
	int failed;
} tstate_t;

typedef struct {
	const char *fn;
	const site_t *sites;
	const chunk_t *chunks;
	pattern_t *pats;
	tstate_t *ts;  // one per thread
	int n_err;
} shared_t;

static void worker_chunk(void *data, long ci, int tid)
{
	shared_t *sh = (shared_t*)data;
	tstate_t *t = &sh->ts[tid];
	const chunk_t *c = &sh->chunks[ci];
	const site_t *s = sh->sites + c->beg;
	int n = c->end - c->beg, i, m = 0, ret;
	hts_reglist_t *rl;
	hts_itr_t *itr;

	if (t->failed) { __sync_fetch_and_add(&sh->n_err, 1); return; }
	if (!t->fp) {  // lazily open a private handle for this thread
		t->fp = sam_open(sh->fn, "r");
		t->hdr = t->fp ? sam_hdr_read(t->fp) : 0;
		t->idx = t->hdr ? sam_index_load(t->fp, sh->fn) : 0;
		t->b = bam_init1();
		if (!t->idx) {
			t->failed = 1;
			__sync_fetch_and_add(&sh->n_err, 1);
			return;
		}
	}

	// One region list for the chunk; the iterator takes ownership of it
	rl = (hts_reglist_t*)calloc(1, sizeof(hts_reglist_t));
	rl->intervals = (hts_pair_pos_t*)malloc(n * sizeof(hts_pair_pos_t));
	for (i = 0; i < n; ++i) {
		if (m > 0 && rl->intervals[m-1].end > s[i].pos) continue;  // same position twice
		rl->intervals[m].beg = s[i].pos;
		rl->intervals[m].end = s[i].pos + 1;
		++m;
	}
	rl->reg = sam_hdr_tid2name(t->hdr, s[0].tid);
	rl->tid = s[0].tid;
	rl->count = m;
	rl->min_beg = rl->intervals[0].beg;
	rl->max_end = rl->intervals[m-1].end;

	itr = sam_itr_regions(t->idx, t->hdr, rl, 1);
	if (!itr) {
		fprintf(stderr, "Warning: failed to create iterator for %s:%d-%d\n",
		        rl->reg, s[0].pos + 1, s[n-1].pos + 1);
		__sync_fetch_and_add(&sh->n_err, 1);
		return;
	}
	while ((ret = sam_itr_multi_next(t->fp, itr, t->b)) >= 0) {
		if (skip_read(t->b)) continue;
		count_read(t->b, s, n, sh->pats);
	}
	if (ret < -1) {
		fprintf(stderr, "Error: truncated or corrupt input in %s\n", sh->fn);
		__sync_fetch_and_add(&sh->n_err, 1);
	}
	hts_itr_destroy(itr);
}

static int count_indexed(const char *fn, int n_thread, const site_t *sites,
                         const chunk_t *chunks, int n_chunks, pattern_t *pats)
{
	shared_t sh;
	int i;
	sh.fn = fn, sh.sites = sites, sh.chunks = chunks, sh.pats = pats, sh.n_err = 0;
	sh.ts = (tstate_t*)calloc(n_thread, sizeof(tstate_t));
	kt_for(n_thread, worker_chunk, &sh, n_chunks);
	for (i = 0; i < n_thread; ++i) {
		tstate_t *t = &sh.ts[i];
		if (t->b) bam_destroy1(t->b);
		if (t->idx) hts_idx_destroy(t->idx);
		if (t->hdr) sam_hdr_destroy(t->hdr);
		if (t->fp) sam_close(t->fp);
	}
	free(sh.ts);
	return sh.n_err;
}

/*******************
 * Sequential mode *
 *******************/

static int count_sequential(samFile *fp, sam_hdr_t *hdr, int n_thread,
                            const site_t *sites, int n_sites, pattern_t *pats)
{
	int n_ref = sam_hdr_nref(hdr), i, ret;
	int *off = (int*)calloc(n_ref + 1, sizeof(int));  // sites of tid t: [off[t], off[t+1])
	bam1_t *b = bam_init1();

	for (i = 0; i < n_sites; ++i) ++off[sites[i].tid + 1];
	for (i = 0; i < n_ref; ++i) off[i + 1] += off[i];
	if (n_thread > 1) hts_set_threads(fp, n_thread);

	while ((ret = sam_read1(fp, hdr, b)) >= 0) {
		int t = b->core.tid, n;
		if (t < 0 || skip_read(b)) continue;
		n = off[t + 1] - off[t];
		if (n == 0) continue;
		count_read(b, sites + off[t], n, pats);
	}
	bam_destroy1(b);
	free(off);
	if (ret < -1) {
		fprintf(stderr, "Error: truncated or corrupt input\n");
		return 1;
	}
	return 0;
}

// Count variants in one BAM/CRAM file; returns 0 on success
int count_bam_variants(const char *fn, int n_thread, pattern_db_t *db)
{
	samFile *fp;
	sam_hdr_t *hdr;
	hts_idx_t *idx;
	site_t *sites;
	int n_sites, ret;

	fp = sam_open(fn, "r");
	if (!fp) {
		fprintf(stderr, "Error: failed to open BAM file: %s\n", fn);
		return 1;
	}
	hdr = sam_hdr_read(fp);
	if (!hdr) {
		fprintf(stderr, "Error: failed to read BAM header\n");
		sam_close(fp);
		return 1;
	}
	// Each file gets its own contig ID mapping: headers may differ between files
	sites = build_sites(db, hdr, &n_sites);

	idx = sam_index_load(fp, fn);
	if (idx) {
		chunk_t *chunks;
		int n_chunks;
		hts_idx_destroy(idx);  // workers load their own copy
		sam_hdr_destroy(hdr);
		sam_close(fp);
		chunks = build_chunks(sites, n_sites, &n_chunks);
		fprintf(stderr, "[M::%s] Indexed access: %d SNPs in %d chunks on %d threads\n",
		        __func__, n_sites, n_chunks, n_thread);
		ret = count_indexed(fn, n_thread, sites, chunks, n_chunks, db->a);
		free(chunks);
	} else {
		fprintf(stderr, "[M::%s] Warning: no index found for %s, streaming all reads\n", __func__, fn);
		ret = count_sequential(fp, hdr, n_thread, sites, n_sites, db->a);
		sam_hdr_destroy(hdr);
		sam_close(fp);
	}
	free(sites);
	return ret;
}

int main(int argc, char *argv[])
{
	int c, i, n_thread = 4, n_err = 0;
	char *pattern_fn = 0, *out_fn = 0;
	pattern_db_t *db;
	FILE *out_fp;
	uint64_t total_ref = 0, total_alt = 0;
	double avg_depth;
	ketopt_t o = KETOPT_INIT;

	while ((c = ketopt(&o, argc, argv, 1, "p:o:t:", 0)) >= 0) {
		if (c == 'p') pattern_fn = o.arg;
		else if (c == 'o') out_fn = o.arg;
		else if (c == 't') n_thread = atoi(o.arg);
	}
	if (n_thread < 1) n_thread = 1;

	if (!pattern_fn || !out_fn || argc - o.ind < 1) {
		fprintf(stderr, "Usage: bam-vaf-counter [options] -p <patterns.txt> -o <output.vaf> <reads.bam> [reads2.bam ...]\n");
		fprintf(stderr, "Options:\n");
		fprintf(stderr, "  -p FILE   input pattern file\n");
		fprintf(stderr, "  -o FILE   output VAF file\n");
		fprintf(stderr, "  -t INT    number of threads [%d]\n", n_thread);
		fprintf(stderr, "\nNote: directly counts ref/alt bases at SNP positions (no k-mer extraction).\n");
		fprintf(stderr, "      With a .bai/.csi index only reads overlapping SNPs are read, in parallel.\n");
		return 1;
	}

	fprintf(stderr, "[M::%s] Loading patterns...\n", __func__);
	db = load_patterns(pattern_fn);
	if (!db) {
		fprintf(stderr, "Error: failed to load pattern file\n");
		return 1;
	}
	fprintf(stderr, "[M::%s] Loaded %d patterns\n", __func__, db->n);

	fprintf(stderr, "[M::%s] Counting variants in BAM files with %d threads...\n", __func__, n_thread);
	for (i = o.ind; i < argc; ++i) {
		fprintf(stderr, "[M::%s] Processing %s...\n", __func__, argv[i]);
		n_err += count_bam_variants(argv[i], n_thread, db);
	}
	if (n_err) {
		fprintf(stderr, "Error: %d error(s) while reading input; no output written\n", n_err);
		pattern_db_destroy(db);
		return 1;
	}

	// Calculate total counts
	for (i = 0; i < db->n; ++i) {
		total_ref += db->a[i].ref_count;
		total_alt += db->a[i].alt_count;
	}
	avg_depth = (double)(total_ref + total_alt) / (db->n > 0 ? db->n : 1);

	fprintf(stderr, "[M::%s] Writing VAF file...\n", __func__);
	out_fp = fopen(out_fn, "w");
	if (!out_fp) {
		fprintf(stderr, "Error: failed to open output file\n");
		return 1;
	}

	fprintf(out_fp, "# Average depth: %.2f\n", avg_depth);
	fprintf(out_fp, "CHR\tPOS\tRSID\tREF\tALT\tREF_COUNT\tALT_COUNT\tTOTAL_COUNT\tVAF\n");

	for (i = 0; i < db->n; ++i) {
		pattern_t *p = &db->a[i];
		uint32_t total = p->ref_count + p->alt_count;
		double vaf = total > 0 ? (double)p->alt_count / total : 0.0;
		fprintf(out_fp, "%s\t%d\t%s\t%c\t%c\t%u\t%u\t%u\t%.4f\n",
		        p->chr, p->pos, p->rsid, p->ref, p->alt,
		        p->ref_count, p->alt_count, total, vaf);
	}

	fclose(out_fp);
	fprintf(stderr, "[M::%s] Done. Average depth: %.2f\n", __func__, avg_depth);

	pattern_db_destroy(db);
	return 0;
}
