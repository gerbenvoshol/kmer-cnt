/*
 * snp-pattern-gen: Extract unique k-mer patterns from SNP positions
 * 
 * This program identifies SNPs where:
 * - The reference k-mer occurs exactly once in the genome
 * - The alternative k-mer does not occur in the genome
 * 
 * Optimization approach (memory-efficient):
 * 1. First pass: Read BED file and generate candidate k-mers (ref and alt)
 * 2. Second pass: Scan genome and count ONLY the candidate k-mers
 * 3. Third pass: Process SNPs and output those with unique k-mer pairs
 * 
 * This approach stores only ~20K-50K candidate k-mers (from SNPs) instead of
 * millions of k-mers from the entire genome, reducing memory usage by >100x
 * and improving performance.
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <ctype.h>
#include <zlib.h>
#include "ketopt.h"

#include "kseq.h"
KSEQ_INIT(gzFile, gzread)

#include "khashl.h"
KHASHL_MAP_INIT(, kmer_t, kmer, uint64_t, uint32_t, kh_hash_uint64, kh_eq_generic)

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
	char *name;
	char *seq;
	int len;
} fasta_seq_t;

typedef struct {
	int n, m;
	fasta_seq_t *a;
} fasta_db_t;

typedef struct {
	char chr[256];
	int start;
	int end;
	char rsid[256];
	char ref;
	char alt;
} snp_t;

// Read the next SNP from a BED file (chr start end rsid ref alt).
// Lines that are not a single-base SNP (indels, multi-allelic "T,G", malformed)
// are skipped and counted in *n_skipped. Returns 1 on success, 0 at end of file.
static int read_snp(FILE *fp, snp_t *snp, int *n_skipped)
{
	char line[4096], ref[64], alt[64];
	while (fgets(line, sizeof(line), fp)) {
		if (line[0] == '#' || line[0] == '\n' || strncmp(line, "track", 5) == 0 || strncmp(line, "browser", 7) == 0)
			continue;
		if (sscanf(line, "%255s %d %d %255s %63s %63s", snp->chr, &snp->start, &snp->end, snp->rsid, ref, alt) == 6
		    && ref[1] == '\0' && alt[1] == '\0') {
			snp->ref = ref[0], snp->alt = alt[0];
			return 1;
		}
		++*n_skipped;
	}
	return 0;
}

// Load entire FASTA file into memory
fasta_db_t *load_fasta(const char *fn)
{
	gzFile fp;
	kseq_t *ks;
	fasta_db_t *db;
	
	if ((fp = gzopen(fn, "r")) == 0) return 0;
	ks = kseq_init(fp);
	db = (fasta_db_t*)calloc(1, sizeof(fasta_db_t));
	if (!db) {
		kseq_destroy(ks);
		gzclose(fp);
		return 0;
	}
	
	while (kseq_read(ks) >= 0) {
		if (db->n == db->m) {
			fasta_seq_t *tmp;
			db->m = db->m? db->m << 1 : 16;
			tmp = (fasta_seq_t*)realloc(db->a, db->m * sizeof(fasta_seq_t));
			if (!tmp) break;
			db->a = tmp;
		}
		db->a[db->n].name = strdup(ks->name.s);
		db->a[db->n].seq = strdup(ks->seq.s);
		if (!db->a[db->n].name || !db->a[db->n].seq) break;
		db->a[db->n].len = ks->seq.l;
		++db->n;
	}
	
	kseq_destroy(ks);
	gzclose(fp);
	return db;
}

void fasta_db_destroy(fasta_db_t *db)
{
	int i;
	if (db == 0) return;
	for (i = 0; i < db->n; ++i) {
		free(db->a[i].name);
		free(db->a[i].seq);
	}
	free(db->a);
	free(db);
}

// Find sequence by chromosome name
fasta_seq_t *find_seq(fasta_db_t *db, const char *chr)
{
	int i;
	for (i = 0; i < db->n; ++i) {
		if (strcmp(db->a[i].name, chr) == 0)
			return &db->a[i];
	}
	return 0;
}

// Encode k-mer to 64-bit integer
uint64_t encode_kmer(const char *seq, int k)
{
	int i;
	uint64_t kmer = 0;
	for (i = 0; i < k; ++i) {
		int c = seq_nt4_table[(uint8_t)seq[i]];
		if (c >= 4) return UINT64_MAX; // has N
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

// Count only candidate k-mers in entire genome
void count_candidate_kmers(fasta_db_t *db, int k, kmer_t *h)
{
	int i, j, l;
	uint64_t x[2], mask = (1ULL << k*2) - 1, shift = (k - 1) * 2;
	
	for (i = 0; i < db->n; ++i) {
		char *seq = db->a[i].seq;
		int len = db->a[i].len;
		
		for (j = l = 0, x[0] = x[1] = 0; j < len; ++j) {
			int c = seq_nt4_table[(uint8_t)seq[j]];
			if (c < 4) {
				x[0] = (x[0] << 2 | c) & mask;
				x[1] = x[1] >> 2 | (uint64_t)(3 - c) << shift;
				if (++l >= k) {
					uint64_t y = x[0] < x[1] ? x[0] : x[1];
					khint_t itr = kmer_get(h, y);
					// Only count if this k-mer is in our candidate set
					if (itr != kh_end(h)) {
						++kh_val(h, itr);
					}
				}
			} else {
				l = 0;
				x[0] = x[1] = 0;
			}
		}
	}
}

static inline char comp_base(char c)
{
	switch (c) {
	case 'A': return 'T';
	case 'C': return 'G';
	case 'G': return 'C';
	case 'T': return 'A';
	default:  return 'N';
	}
}

enum { NORM_OK, NORM_SWAPPED, NORM_FLIPPED, NORM_FLIPPED_SWAPPED, NORM_FAIL, N_NORM };

// Bring a SNP's alleles to the forward strand of the reference, with REF equal
// to the reference base. SNP panels often give alleles on the minus strand
// and/or in minor/major order instead of REF/ALT.
static int normalize_alleles(const fasta_seq_t *seq, snp_t *snp)
{
	char g, r, a;
	if (snp->start < 0 || snp->start >= seq->len) return NORM_FAIL;
	g = toupper((unsigned char)seq->seq[snp->start]);
	r = toupper((unsigned char)snp->ref);
	a = toupper((unsigned char)snp->alt);
	if (comp_base(r) == 'N' || comp_base(a) == 'N' || comp_base(g) == 'N' || r == a) return NORM_FAIL;
	if (r == g) { snp->ref = r, snp->alt = a; return NORM_OK; }
	if (a == g) { snp->ref = a, snp->alt = r; return NORM_SWAPPED; }
	if (comp_base(r) == g) { snp->ref = g, snp->alt = comp_base(a); return NORM_FLIPPED; }
	if (comp_base(a) == g) { snp->ref = g, snp->alt = comp_base(r); return NORM_FLIPPED_SWAPPED; }
	return NORM_FAIL;
}

// Extract k-mer around SNP position
int extract_snp_kmer(fasta_seq_t *seq, int pos, char alt, int k, char *ref_kmer, char *alt_kmer)
{
	int flank = k / 2;
	int start = pos - flank;
	int i;
	
	if (start < 0 || start + k > seq->len) return 0;
	
	// Check for N bases
	for (i = 0; i < k; ++i) {
		if (seq_nt4_table[(uint8_t)seq->seq[start + i]] >= 4)
			return 0;
	}
	
	// Extract reference k-mer
	memcpy(ref_kmer, seq->seq + start, k);
	ref_kmer[k] = '\0';
	
	// Extract alternative k-mer
	memcpy(alt_kmer, seq->seq + start, k);
	alt_kmer[flank] = alt;
	alt_kmer[k] = '\0';
	
	return 1;
}

int main(int argc, char *argv[])
{
	int c, k = 21;
	char *bed_fn = 0, *fasta_fn = 0, *out_fn = 0;
	FILE *bed_fp, *out_fp;
	fasta_db_t *db;
	kmer_t *h;
	snp_t snp;
	char ref_kmer[128], alt_kmer[128];
	int n_total = 0, n_unique = 0, n_candidate = 0, n_norm[N_NORM] = {0}, n_fail_reported = 0;
	int n_bad = 0, n_bad_pass1 = 0;
	ketopt_t o = KETOPT_INIT;
	
	while ((c = ketopt(&o, argc, argv, 1, "k:b:f:o:", 0)) >= 0) {
		if (c == 'k') k = atoi(o.arg);
		else if (c == 'b') bed_fn = o.arg;
		else if (c == 'f') fasta_fn = o.arg;
		else if (c == 'o') out_fn = o.arg;
	}
	
	if (k % 2 == 0) {
		fprintf(stderr, "Error: k must be odd\n");
		return 1;
	}
	
	if (!bed_fn || !fasta_fn || !out_fn) {
		fprintf(stderr, "Usage: snp-pattern-gen -k %d -b <snps.bed> -f <ref.fa> -o <patterns.txt>\n", k);
		fprintf(stderr, "Options:\n");
		fprintf(stderr, "  -k INT    k-mer length (must be odd) [%d]\n", k);
		fprintf(stderr, "  -b FILE   input BED file with SNPs\n");
		fprintf(stderr, "  -f FILE   input reference genome FASTA file\n");
		fprintf(stderr, "  -o FILE   output pattern file\n");
		return 1;
	}
	
	fprintf(stderr, "[M::%s] Loading reference genome...\n", __func__);
	db = load_fasta(fasta_fn);
	if (!db) {
		fprintf(stderr, "Error: failed to load FASTA file\n");
		return 1;
	}
	fprintf(stderr, "[M::%s] Loaded %d sequences\n", __func__, db->n);
	
	// First pass: read BED file and generate candidate k-mers
	fprintf(stderr, "[M::%s] Generating candidate k-mers from BED file...\n", __func__);
	bed_fp = fopen(bed_fn, "r");
	if (!bed_fp) {
		fprintf(stderr, "Error: failed to open BED file\n");
		fasta_db_destroy(db);
		return 1;
	}
	
	h = kmer_init();
	while (read_snp(bed_fp, &snp, &n_bad_pass1)) {
		fasta_seq_t *seq = find_seq(db, snp.chr);
		
		if (!seq) continue;
		if (normalize_alleles(seq, &snp) == NORM_FAIL) continue;
		
		if (extract_snp_kmer(seq, snp.start, snp.alt, k, ref_kmer, alt_kmer)) {
			uint64_t ref_enc = encode_kmer(ref_kmer, k);
			uint64_t alt_enc = encode_kmer(alt_kmer, k);
			
			if (ref_enc == UINT64_MAX || alt_enc == UINT64_MAX) continue;
			
			uint64_t ref_can = canonical_kmer(ref_enc, k);
			uint64_t alt_can = canonical_kmer(alt_enc, k);
			
			// Initialize candidate k-mers with count 0
			khint_t itr;
			int absent;
			itr = kmer_put(h, ref_can, &absent);
			if (absent) {
				kh_val(h, itr) = 0;
				++n_candidate;
			}
			itr = kmer_put(h, alt_can, &absent);
			if (absent) {
				kh_val(h, itr) = 0;
				++n_candidate;
			}
		}
	}
	fclose(bed_fp);
	fprintf(stderr, "[M::%s] Generated %d candidate k-mers\n", __func__, n_candidate);
	
	// Second pass: count only candidate k-mers in genome
	fprintf(stderr, "[M::%s] Counting candidate k-mers in genome...\n", __func__);
	count_candidate_kmers(db, k, h);
	fprintf(stderr, "[M::%s] Finished counting k-mers\n", __func__);
	
	// Third pass: process SNPs and output unique pairs
	bed_fp = fopen(bed_fn, "r");
	if (!bed_fp) {
		fprintf(stderr, "Error: failed to open BED file\n");
		kmer_destroy(h);
		fasta_db_destroy(db);
		return 1;
	}
	
	out_fp = fopen(out_fn, "w");
	if (!out_fp) {
		fprintf(stderr, "Error: failed to open output file\n");
		fclose(bed_fp);
		kmer_destroy(h);
		fasta_db_destroy(db);
		return 1;
	}
	
	fprintf(stderr, "[M::%s] Processing SNPs...\n", __func__);
	while (read_snp(bed_fp, &snp, &n_bad)) {
		fasta_seq_t *seq = find_seq(db, snp.chr);
		++n_total;
		
		if (!seq) {
			fprintf(stderr, "Warning: chromosome %s not found\n", snp.chr);
			continue;
		}
		++n_norm[normalize_alleles(seq, &snp)];
		if (n_norm[NORM_FAIL] > n_fail_reported) {
			if (n_fail_reported < 10)
				fprintf(stderr, "Warning: skipping %s (%s:%d): alleles %c/%c do not match reference base %c\n",
				        snp.rsid, snp.chr, snp.start, snp.ref, snp.alt,
				        snp.start >= 0 && snp.start < seq->len ? seq->seq[snp.start] : '?');
			n_fail_reported = n_norm[NORM_FAIL];
			continue;
		}
		
		if (extract_snp_kmer(seq, snp.start, snp.alt, k, ref_kmer, alt_kmer)) {
			uint64_t ref_enc = encode_kmer(ref_kmer, k);
			uint64_t alt_enc = encode_kmer(alt_kmer, k);
			
			if (ref_enc == UINT64_MAX || alt_enc == UINT64_MAX) continue;
			
			uint64_t ref_can = canonical_kmer(ref_enc, k);
			uint64_t alt_can = canonical_kmer(alt_enc, k);
			
			khint_t ref_itr = kmer_get(h, ref_can);
			khint_t alt_itr = kmer_get(h, alt_can);
			
			// Check if ref k-mer occurs exactly once and alt k-mer occurs zero times
			if (ref_itr != kh_end(h) && kh_val(h, ref_itr) == 1 &&
			    alt_itr != kh_end(h) && kh_val(h, alt_itr) == 0) {
				fprintf(out_fp, "%s\t%d\t%d\t%s\t%c\t%c\t%s\t%s\n",
				        snp.chr, snp.start, snp.end, snp.rsid, snp.ref, snp.alt,
				        ref_kmer, alt_kmer);
				++n_unique;
			}
		}
	}
	
	fprintf(stderr, "[M::%s] Alleles vs reference: %d as given, %d REF/ALT swapped, %d minus strand, "
	        "%d minus strand and swapped, %d skipped (no match / not a SNP)\n", __func__,
	        n_norm[NORM_OK], n_norm[NORM_SWAPPED], n_norm[NORM_FLIPPED],
	        n_norm[NORM_FLIPPED_SWAPPED], n_norm[NORM_FAIL]);
	if (n_bad)
		fprintf(stderr, "[M::%s] Warning: skipped %d BED lines that are not single-base SNPs (indels, multi-allelic, malformed)\n", __func__, n_bad);
	fprintf(stderr, "[M::%s] Total SNPs: %d, Unique k-mer pairs: %d\n", __func__, n_total, n_unique);
	
	fclose(bed_fp);
	fclose(out_fp);
	kmer_destroy(h);
	fasta_db_destroy(db);
	
	return 0;
}
