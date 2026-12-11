#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <sys/time.h>
#include "ketopt.h"
#include "kthread.h"

#include "htslib/htslib/bgzf.h"

#include "kseq.h"
static inline int bgzf_read_int(BGZF *fp, void *buf, int len) { return (int)bgzf_read(fp, buf, len); }
KSEQ_INIT(BGZF*, bgzf_read_int)

#include "khashl.h"

/*
 * vaf-counter: count SNP ref/alt k-mers in FASTA/FASTQ reads.
 *
 * Reads are read in blocks by one thread (BGZF input is decompressed in
 * parallel) while the previous block is processed by all threads: each takes
 * a slice of reads, extracts canonical k-mers and looks them up. A small
 * cache-resident bit filter rejects nearly all k-mers before the hash lookup.
 */

// Performance statistics structure
typedef struct {
	double time_pattern_load;
	double time_kmer_map_create;
	double time_kmer_counting;
	double time_output_write;
	uint64_t total_kmers_extracted;
	uint64_t total_sequences_processed;
	uint64_t total_bases_processed;
	int verbose;
} perf_stats_t;

// Global performance stats
static perf_stats_t g_perf_stats = {0};

// Timing helper functions
static inline double get_time(void) {
	struct timeval tv;
	gettimeofday(&tv, NULL);
	return tv.tv_sec + tv.tv_usec * 1e-6;
}

// Fast hash function for k-mers
// K-mers are already well-distributed due to canonical representation,
// so we can use a simple multiplicative hash instead of the complex kh_hash_uint64
static inline khint_t kmer_hash(uint64_t key) {
	// Simple multiplicative hash with good avalanche properties
	// Uses MurmurHash3-inspired finalizer for fast mixing
	key ^= key >> 33;
	key *= 0xff51afd7ed558ccdULL;
	key ^= key >> 33;
	return (khint_t)key;
}

// Use cached hash variant for better performance during collision resolution
// This stores the hash value in each bucket to avoid recomputing during probing
KHASHL_CMAP_INIT(, kmer_cnt_t, kmer_cnt, uint64_t, uint32_t, kmer_hash, kh_eq_generic)

#define KMER_REF_FLAG 0  // Flag for reference k-mer in combined map
#define KMER_ALT_FLAG 1  // Flag for alternative k-mer in combined map

const unsigned char seq_nt4_table[256] = {
	0, 1, 2, 3,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 0, 4, 1,  4, 4, 4, 2,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  3, 3, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 0, 4, 1,  4, 4, 4, 2,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  3, 3, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4
};

typedef struct {
	char chr[256];
	int start;
	int end;
	char rsid[256];
	char ref;
	char alt;
	char ref_kmer[128];
	char alt_kmer[128];
	uint32_t ref_count;
	uint32_t alt_count;
} pattern_t;

typedef struct {
	int n, m;
	pattern_t *a;
} pattern_db_t;

// Encode k-mer to 64-bit integer
uint64_t encode_kmer(const char *seq, int k)
{
	int i;
	uint64_t kmer = 0;
	for (i = 0; i < k; ++i) {
		int c = seq_nt4_table[(uint8_t)seq[i]];
		if (c >= 4) return UINT64_MAX;
		kmer = (kmer << 2) | c;
	}
	return kmer;
}

// Reverse complement
uint64_t revcomp_kmer(uint64_t kmer, int k)
{
	int i;
	uint64_t rc = 0;
	for (i = 0; i < k; ++i) {
		rc = (rc << 2) | (3 - (kmer & 3));
		kmer >>= 2;
	}
	return rc;
}

// Get canonical k-mer
uint64_t canonical_kmer(uint64_t kmer, int k)
{
	uint64_t rc = revcomp_kmer(kmer, k);
	return kmer < rc ? kmer : rc;
}

// Load pattern file
pattern_db_t *load_patterns(const char *fn, int k)
{
	FILE *fp;
	pattern_db_t *db;
	pattern_t pat;
	
	fp = fopen(fn, "r");
	if (!fp) return 0;
	
	db = (pattern_db_t*)calloc(1, sizeof(pattern_db_t));
	if (!db) {
		fclose(fp);
		return 0;
	}
	
	while (fscanf(fp, "%255s%d%d%255s %c %c%127s%127s", 
	              pat.chr, &pat.start, &pat.end, pat.rsid, 
	              &pat.ref, &pat.alt, pat.ref_kmer, pat.alt_kmer) == 8) {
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

// Create combined hash table mapping k-mer to (pattern_index << 1) | is_alt
// This allows both ref and alt k-mers in a single map
// Note: Assumes k-mers are unique (each k-mer appears in only one pattern)
// This should be guaranteed by snp-pattern-gen which filters for uniqueness
kmer_cnt_t *create_combined_kmer_map(pattern_db_t *db, int k)
{
	kmer_cnt_t *h;
	int i, absent, n_collisions = 0;
	khint_t itr;
	
	// Check for pattern index overflow (max index that can be safely encoded)
	if (db->n > (INT32_MAX >> 1)) {
		fprintf(stderr, "Error: too many patterns (%d), maximum is %d\n", 
		        db->n, INT32_MAX >> 1);
		return NULL;
	}
	
	h = kmer_cnt_init();
	// Pre-allocate hash table to avoid frequent resizing
	// We'll have 2 k-mers per pattern (ref and alt)
	// Allocate db->n * 3 to provide sufficient space with typical hash table load factors
	// This reduces the number of rehashing operations during insertion
	kmer_cnt_cm_resize(h, db->n * 3);
	
	for (i = 0; i < db->n; ++i) {
		uint64_t kmer;
		
		// Add reference k-mer
		kmer = encode_kmer(db->a[i].ref_kmer, k);
		if (kmer != UINT64_MAX) {
			uint64_t can = canonical_kmer(kmer, k);
			itr = kmer_cnt_put(h, can, &absent);
			if (absent) {
				kh_val(h, itr) = (i << 1) | KMER_REF_FLAG; // Encode pattern index and ref flag
			} else {
				++n_collisions;
			}
		}
		
		// Add alternative k-mer
		kmer = encode_kmer(db->a[i].alt_kmer, k);
		if (kmer != UINT64_MAX) {
			uint64_t can = canonical_kmer(kmer, k);
			itr = kmer_cnt_put(h, can, &absent);
			if (absent) {
				kh_val(h, itr) = (i << 1) | KMER_ALT_FLAG; // Encode pattern index and alt flag
			} else {
				++n_collisions;
			}
		}
	}
	
	if (n_collisions > 0) {
		fprintf(stderr, "[W::%s] Warning: %d k-mer collisions detected. "
		        "Some patterns may have overlapping k-mers.\n", __func__, n_collisions);
	}
	
	return h;
}

// Prefilter: one bit per hash bucket, sized to stay in L2 cache. Almost all
// k-mers from reads are not SNP k-mers; the filter rejects them without a
// hash table probe.
#define FILTER_BITS 21

static inline uint64_t filter_hash(uint64_t key)
{
	key ^= key >> 31;
	key *= 0x9e3779b97f4a7c15ULL;
	return key >> (64 - FILTER_BITS);
}

static uint64_t *build_filter(const kmer_cnt_t *h)
{
	uint64_t *f = (uint64_t*)calloc(1 << (FILTER_BITS - 6), sizeof(uint64_t));
	khint_t itr;
	for (itr = 0; itr < kh_end(h); ++itr) {
		if (!kh_exist(h, itr)) continue;
		uint64_t b = filter_hash(kh_key(h, itr));
		f[b >> 6] |= 1ULL << (b & 63);
	}
	return f;
}

// Global data for pipeline threading
typedef struct {
	int k, block_len, n_thread;
	kseq_t *ks;
	kmer_cnt_t *kmer_map;  // Combined map for both ref and alt k-mers
	const uint64_t *filter;
	pattern_db_t *db;
	uint64_t total_bases;  // Track total bases for performance stats
	uint64_t total_seqs;   // Track total sequences for performance stats
	uint64_t total_kmers;
	int read_err;          // last kseq_read() return value if < -1
} pipeline_t;

// One block of reads, stored back to back in a single buffer
typedef struct {
	pipeline_t *p;
	int n, m;          // number of reads
	int64_t *off;      // read i is seq[off[i] .. off[i+1])
	char *seq;
	int64_t l_seq, m_seq;
	int n_slice;
} block_t;

// Extract canonical k-mers from a range of reads and count the SNP k-mers
static void worker_slice(void *data, long si, int tid)
{
	block_t *b = (block_t*)data;
	pipeline_t *p = b->p;
	const int k = p->k;
	const uint64_t mask = k < 32 ? (1ULL << 2*k) - 1 : ~0ULL, shift = (uint64_t)(k - 1) * 2;
	const uint64_t *filter = p->filter;
	kmer_cnt_t *h = p->kmer_map;
	pattern_t *pats = p->db->a;
	int r0 = (int)((int64_t)b->n * si / b->n_slice), r1 = (int)((int64_t)b->n * (si + 1) / b->n_slice);
	uint64_t n_kmers = 0;
	int r;

	for (r = r0; r < r1; ++r) {
		const char *seq = b->seq + b->off[r];
		int64_t i, len = b->off[r + 1] - b->off[r];
		uint64_t x0 = 0, x1 = 0;
		int l = 0;
		for (i = 0; i < len; ++i) {
			int c = seq_nt4_table[(uint8_t)seq[i]];
			if (__builtin_expect(c < 4, 1)) {
				x0 = (x0 << 2 | c) & mask;
				x1 = x1 >> 2 | (uint64_t)(3 - c) << shift;
				if (++l >= k) {
					uint64_t y = x0 < x1 ? x0 : x1, fb = filter_hash(y);
					++n_kmers;
					if (__builtin_expect(!(filter[fb >> 6] >> (fb & 63) & 1), 1)) continue;
					khint_t itr = kmer_cnt_get(h, y);
					if (itr != kh_end(h)) {
						uint32_t val = kh_val(h, itr);
						uint32_t *cnt = (val & 1) ? &pats[val >> 1].alt_count : &pats[val >> 1].ref_count;
						__atomic_fetch_add(cnt, 1, __ATOMIC_RELAXED);
					}
				}
			} else {
				l = 0, x0 = x1 = 0;
			}
		}
	}
	__atomic_fetch_add(&p->total_kmers, n_kmers, __ATOMIC_RELAXED);
}

static void block_destroy(block_t *b)
{
	if (b) { free(b->off); free(b->seq); free(b); }
}

// Pipeline worker: step 0 reads a block (one thread), step 1 counts it (all threads)
static void *worker_pipeline(void *data, int step, void *in)
{
	pipeline_t *p = (pipeline_t*)data;

	if (step == 0) {
		block_t *b = (block_t*)calloc(1, sizeof(block_t));
		b->p = p;
		b->m = 1024;
		b->off = (int64_t*)malloc((b->m + 1) * sizeof(int64_t));
		b->m_seq = p->block_len + 4096;
		b->seq = (char*)malloc(b->m_seq);
		b->off[0] = 0;
		int r;
		while ((r = kseq_read(p->ks)) >= 0) {
			int64_t l = p->ks->seq.l;
			if (l < p->k) continue;
			if (b->n == b->m) {
				b->m += b->m >> 1;
				b->off = (int64_t*)realloc(b->off, (b->m + 1) * sizeof(int64_t));
			}
			if (b->l_seq + l > b->m_seq) {
				b->m_seq = b->l_seq + l + (b->m_seq >> 1);
				b->seq = (char*)realloc(b->seq, b->m_seq);
			}
			memcpy(b->seq + b->l_seq, p->ks->seq.s, l);
			b->l_seq += l;
			b->off[++b->n] = b->l_seq;
			p->total_bases += l;
			p->total_seqs++;
			if (b->l_seq >= p->block_len) break;
		}
		if (r < -1) p->read_err = r;
		if (b->n == 0) {
			block_destroy(b);
			return 0;
		}
		return b;
	} else {
		block_t *b = (block_t*)in;
		b->n_slice = p->n_thread * 8;
		if (b->n_slice > b->n) b->n_slice = b->n;
		kt_for(p->n_thread, worker_slice, b, b->n_slice);
		block_destroy(b);
	}
	return 0;
}

// Count k-mers in a FASTA/FASTQ file (plain, gzip or BGZF; "-" for stdin).
// Returns 0 on success.
int count_fastq_kmers(const char *fn, int k, int n_thread, int block_size,
                      kmer_cnt_t *kmer_map, const uint64_t *filter, pattern_db_t *db)
{
	pipeline_t pl;
	BGZF *fp;
	double t0 = get_time();
	int ret;

	if ((fp = bgzf_open(fn, "r")) == 0) {
		fprintf(stderr, "Error: failed to open %s\n", fn);
		return 1;
	}
	// BGZF blocks (bgzip output) can be decompressed in parallel; plain gzip cannot
	if (bgzf_compression(fp) == 2 && n_thread > 1)
		bgzf_mt(fp, n_thread, 256);

	memset(&pl, 0, sizeof(pl));
	pl.ks = kseq_init(fp);
	pl.k = k;
	pl.n_thread = n_thread;
	pl.block_len = block_size;
	pl.kmer_map = kmer_map;
	pl.filter = filter;
	pl.db = db;

	kt_pipeline(2, worker_pipeline, &pl, 2);

	ret = pl.read_err < -1 || fp->errcode ? 1 : 0;
	if (ret) fprintf(stderr, "Error: failed to read %s (truncated or corrupt?)\n", fn);

	__atomic_fetch_add(&g_perf_stats.total_bases_processed, pl.total_bases, __ATOMIC_RELAXED);
	__atomic_fetch_add(&g_perf_stats.total_sequences_processed, pl.total_seqs, __ATOMIC_RELAXED);
	__atomic_fetch_add(&g_perf_stats.total_kmers_extracted, pl.total_kmers, __ATOMIC_RELAXED);

	if (g_perf_stats.verbose) {
		double elapsed = get_time() - t0;
		fprintf(stderr, "[V::%s] Processed %s: %llu sequences, %llu bases in %.2f sec (%.2f Mbases/sec)\n",
		        __func__, fn, (unsigned long long)pl.total_seqs, (unsigned long long)pl.total_bases,
		        elapsed, pl.total_bases / elapsed / 1e6);
	}

	kseq_destroy(pl.ks);
	bgzf_close(fp);
	return ret;
}

// Input files (e.g. R1/R2, several lanes) are read concurrently: with plain
// gzip each file's reader is limited to one core for decompression.
typedef struct {
	char **fn;
	int k, n_thread, block_size, n_err;
	kmer_cnt_t *kmer_map;
	const uint64_t *filter;
	pattern_db_t *db;
} files_t;

static void worker_file(void *data, long i, int tid)
{
	files_t *f = (files_t*)data;
	fprintf(stderr, "[M::%s] Processing %s...\n", __func__, f->fn[i]);
	if (count_fastq_kmers(f->fn[i], f->k, f->n_thread, f->block_size, f->kmer_map, f->filter, f->db))
		__atomic_fetch_add(&f->n_err, 1, __ATOMIC_RELAXED);
}

int main(int argc, char *argv[])
{
	int c, k = 21, i, n_thread = 4, block_size = 10000000;
	char *pattern_fn = 0, *out_fn = 0;
	pattern_db_t *db;
	kmer_cnt_t *kmer_map;
	uint64_t *filter;
	int n_err = 0;
	FILE *out_fp;
	uint64_t total_ref = 0, total_alt = 0;
	double avg_depth;
	double t_start, t_end;
	ketopt_t o = KETOPT_INIT;
	
	g_perf_stats.verbose = 0;
	
	while ((c = ketopt(&o, argc, argv, 1, "k:p:o:t:b:v", 0)) >= 0) {
		if (c == 'k') k = atoi(o.arg);
		else if (c == 'p') pattern_fn = o.arg;
		else if (c == 'o') out_fn = o.arg;
		else if (c == 't') n_thread = atoi(o.arg);
		else if (c == 'b') block_size = atoi(o.arg);
		else if (c == 'v') g_perf_stats.verbose = 1;
	}
	
	if (n_thread < 1) n_thread = 1;
	if (k < 1 || k > 32) {
		fprintf(stderr, "Error: k must be between 1 and 32\n");
		return 1;
	}
	if (!pattern_fn || !out_fn || argc - o.ind < 1) {
		fprintf(stderr, "Usage: vaf-counter [options] -p <patterns.txt> -o <output.vaf> <reads.fq> [reads2.fq ...]\n");
		fprintf(stderr, "Options:\n");
		fprintf(stderr, "  -k INT    k-mer length [%d]\n", k);
		fprintf(stderr, "  -p FILE   input pattern file\n");
		fprintf(stderr, "  -o FILE   output VAF file\n");
		fprintf(stderr, "  -t INT    number of threads [%d]\n", n_thread);
		fprintf(stderr, "  -b INT    block size [%d]\n", block_size);
		fprintf(stderr, "  -v        verbose mode (report performance statistics)\n");
		return 1;
	}
	
	t_start = get_time();
	
	fprintf(stderr, "[M::%s] Loading patterns...\n", __func__);
	t_end = get_time();
	db = load_patterns(pattern_fn, k);
	if (!db) {
		fprintf(stderr, "Error: failed to load pattern file\n");
		return 1;
	}
	g_perf_stats.time_pattern_load = get_time() - t_end;
	fprintf(stderr, "[M::%s] Loaded %d patterns in %.3f sec\n", __func__, db->n, g_perf_stats.time_pattern_load);
	
	fprintf(stderr, "[M::%s] Creating k-mer map...\n", __func__);
	t_end = get_time();
	kmer_map = create_combined_kmer_map(db, k);
	if (!kmer_map) {
		fprintf(stderr, "Error: failed to create k-mer map\n");
		pattern_db_destroy(db);
		return 1;
	}
	filter = build_filter(kmer_map);
	g_perf_stats.time_kmer_map_create = get_time() - t_end;
	if (g_perf_stats.verbose) {
		fprintf(stderr, "[V::%s] Created k-mer map with %d entries in %.3f sec\n", 
		        __func__, kh_size(kmer_map), g_perf_stats.time_kmer_map_create);
	}
	
	fprintf(stderr, "[M::%s] Counting k-mers in FASTQ files with %d threads...\n", __func__, n_thread);
	t_end = get_time();
	{
		files_t f;
		int n_files = argc - o.ind;
		int n_conc = n_files < n_thread ? n_files : n_thread;  // files read at the same time
		f.fn = argv + o.ind, f.k = k, f.block_size = block_size, f.n_err = 0;
		f.n_thread = n_thread / n_conc > 0 ? n_thread / n_conc : 1;
		f.kmer_map = kmer_map, f.filter = filter, f.db = db;
		kt_for(n_conc, worker_file, &f, n_files);
		n_err = f.n_err;
	}
	if (n_err) {
		fprintf(stderr, "Error: %d input file(s) could not be read completely; no output written\n", n_err);
		return 1;
	}
	g_perf_stats.time_kmer_counting = get_time() - t_end;
	
	// Calculate total counts
	for (i = 0; i < db->n; ++i) {
		total_ref += db->a[i].ref_count;
		total_alt += db->a[i].alt_count;
	}
	avg_depth = (double)(total_ref + total_alt) / (db->n > 0 ? db->n : 1);
	
	fprintf(stderr, "[M::%s] Writing VAF file...\n", __func__);
	t_end = get_time();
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
		        p->chr, p->start, p->rsid, p->ref, p->alt,
		        p->ref_count, p->alt_count, total, vaf);
	}
	
	fclose(out_fp);
	g_perf_stats.time_output_write = get_time() - t_end;
	
	fprintf(stderr, "[M::%s] Done. Average depth: %.2f\n", __func__, avg_depth);
	
	// Print performance statistics if verbose mode enabled
	if (g_perf_stats.verbose) {
		double total_time = get_time() - t_start;
		fprintf(stderr, "\n=== Performance Statistics ===\n");
		fprintf(stderr, "Total runtime:           %.3f sec\n", total_time);
		fprintf(stderr, "  Pattern loading:       %.3f sec (%.1f%%)\n", 
		        g_perf_stats.time_pattern_load, 100.0 * g_perf_stats.time_pattern_load / total_time);
		fprintf(stderr, "  K-mer map creation:    %.3f sec (%.1f%%)\n", 
		        g_perf_stats.time_kmer_map_create, 100.0 * g_perf_stats.time_kmer_map_create / total_time);
		fprintf(stderr, "  K-mer counting:        %.3f sec (%.1f%%)\n", 
		        g_perf_stats.time_kmer_counting, 100.0 * g_perf_stats.time_kmer_counting / total_time);
		fprintf(stderr, "  Output writing:        %.3f sec (%.1f%%)\n", 
		        g_perf_stats.time_output_write, 100.0 * g_perf_stats.time_output_write / total_time);
		fprintf(stderr, "\nThroughput:\n");
		fprintf(stderr, "  Sequences processed:   %llu\n", (unsigned long long)g_perf_stats.total_sequences_processed);
		fprintf(stderr, "  Bases processed:       %llu (%.2f Mbases)\n", 
		        (unsigned long long)g_perf_stats.total_bases_processed,
		        g_perf_stats.total_bases_processed / 1e6);
		fprintf(stderr, "  K-mers extracted:      %llu (%.2f million)\n",
		        (unsigned long long)g_perf_stats.total_kmers_extracted,
		        g_perf_stats.total_kmers_extracted / 1e6);
		if (g_perf_stats.time_kmer_counting > 0) {
			fprintf(stderr, "  Speed:                 %.2f Mbases/sec\n",
			        g_perf_stats.total_bases_processed / g_perf_stats.time_kmer_counting / 1e6);
			fprintf(stderr, "  K-mer throughput:      %.2f million k-mers/sec\n",
			        g_perf_stats.total_kmers_extracted / g_perf_stats.time_kmer_counting / 1e6);
		}
		fprintf(stderr, "\nMemory:\n");
		fprintf(stderr, "  Patterns:              %d\n", db->n);
		fprintf(stderr, "  Hash table entries:    %d\n", kh_size(kmer_map));
		fprintf(stderr, "  Hash table capacity:   %d\n", kh_capacity(kmer_map));
		fprintf(stderr, "  Hash table load:       %.1f%%\n", 
		        100.0 * kh_size(kmer_map) / kh_capacity(kmer_map));
		
		fprintf(stderr, "\nOptimizations:\n");
		fprintf(stderr, "  Threads:               %d workers\n", n_thread);
		fprintf(stderr, "==============================\n");
	}
	
	free(filter);
	kmer_cnt_destroy(kmer_map);
	pattern_db_destroy(db);
	
	return 0;
}
