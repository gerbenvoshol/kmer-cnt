/*
 * vcf-vaf-counter: Generate VAF files from VCF files
 * 
 * This program reads genotype information from VCF files and generates
 * VAF files compatible with the correlation-matrix and match-classifier tools.
 *
 * With a .tbi/.csi index only the SNP positions are read (htslib synced reader
 * with regions); without one the whole file is streamed. Either way BGZF
 * decompression is multithreaded and records are matched to SNPs by binary
 * search instead of a linear scan.
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include "ketopt.h"

#include "htslib/htslib/vcf.h"
#include "htslib/htslib/hts.h"
#include "htslib/htslib/synced_bcf_reader.h"
#include "htslib/htslib/kstring.h"
#include "htslib/htslib/regidx.h"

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
	int seen;   // some VCF record overlaps this position
} pattern_t;

typedef struct {
	int n, m;
	pattern_t *a;
} pattern_db_t;

// Load pattern file
pattern_db_t *load_patterns(const char *fn)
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
		pat.seen = 0;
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

// Patterns sorted by (chr, start), grouped per chromosome
typedef struct {
	const char *chr;
	int beg, end;   // [beg, end) into the sorted order
} chr_group_t;

typedef struct {
	int *ord;       // pattern indices sorted by (chr, start)
	int n_grp;
	chr_group_t *grp;
} site_index_t;

static const pattern_db_t *g_sort_db;
static int ord_cmp(const void *a, const void *b)
{
	const pattern_t *x = &g_sort_db->a[*(const int*)a], *y = &g_sort_db->a[*(const int*)b];
	int c = strcmp(x->chr, y->chr);
	if (c) return c;
	if (x->start != y->start) return x->start < y->start ? -1 : 1;
	return *(const int*)a - *(const int*)b;
}

static site_index_t *site_index_build(const pattern_db_t *db)
{
	site_index_t *si = (site_index_t*)calloc(1, sizeof(site_index_t));
	int i;
	si->ord = (int*)malloc((db->n > 0 ? db->n : 1) * sizeof(int));
	si->grp = (chr_group_t*)malloc((db->n > 0 ? db->n : 1) * sizeof(chr_group_t));
	for (i = 0; i < db->n; ++i) si->ord[i] = i;
	g_sort_db = db;
	qsort(si->ord, db->n, sizeof(int), ord_cmp);
	for (i = 0; i < db->n; ++i) {
		const char *chr = db->a[si->ord[i]].chr;
		if (si->n_grp == 0 || strcmp(si->grp[si->n_grp-1].chr, chr) != 0) {
			si->grp[si->n_grp].chr = chr;
			si->grp[si->n_grp].beg = i;
			++si->n_grp;
		}
		si->grp[si->n_grp-1].end = i + 1;
	}
	return si;
}

static void site_index_destroy(site_index_t *si)
{
	if (si) { free(si->ord); free(si->grp); free(si); }
}

// Positions closer than this are fetched as one region: one seek per region
// costs a BGZF block decompression, scanning a few extra records is cheaper.
#define REGION_MERGE_GAP 65536

// Region string "chr:beg-end,..." (1-based) covering all pattern positions
static char *site_index_regions(const site_index_t *si, const pattern_db_t *db)
{
	kstring_t ks = {0, 0, 0};
	int g, i;
	for (g = 0; g < si->n_grp; ++g) {
		const chr_group_t *gr = &si->grp[g];
		int beg = db->a[si->ord[gr->beg]].start, end = beg;
		for (i = gr->beg + 1; i <= gr->end; ++i) {
			int pos = i < gr->end ? db->a[si->ord[i]].start : -1;
			if (i < gr->end && pos - end <= REGION_MERGE_GAP) {
				end = pos;
				continue;
			}
			ksprintf(&ks, "%s%s:%d-%d", ks.l ? "," : "", gr->chr, beg + 1, end + 1);
			beg = end = pos;
		}
	}
	return ks.s;
}

// Process VCF file and extract genotype information
// Returns 0 on success
int process_vcf(const char *fn, pattern_db_t *db, int sample_idx, int min_depth, int n_thread)
{
	bcf_srs_t *sr;
	bcf_hdr_t *hdr;
	bcf1_t *rec;
	site_index_t *si;
	char *regions;
	int ngt_arr = 0, ndp_arr = 0, nad_arr = 0, ret = 0;
	int *gt_arr = NULL, *dp_arr = NULL, *ad_arr = NULL;
	int cur_rid = -1, gb = 0, ge = 0;  // sorted range of patterns on the current contig

	si = site_index_build(db);
	regions = site_index_regions(si, db);

	// Try indexed access to just the SNP positions first
	sr = bcf_sr_init();
	if (n_thread > 1) bcf_sr_set_threads(sr, n_thread);
	if (regions && bcf_sr_set_regions(sr, regions, 0) < 0) {
		fprintf(stderr, "Error: failed to set regions\n");
		ret = 1;
		goto end;
	}
	if (!bcf_sr_add_reader(sr, fn)) {
		if (sr->errnum != idx_load_failed && sr->errnum != not_bgzf) {
			fprintf(stderr, "Error: failed to open VCF file %s: %s\n", fn, bcf_sr_strerror(sr->errnum));
			ret = 1;
			goto end;
		}
		fprintf(stderr, "[M::%s] Warning: no index found for %s, streaming all records\n", __func__, fn);
		bcf_sr_destroy(sr);
		sr = bcf_sr_init();
		if (n_thread > 1) bcf_sr_set_threads(sr, n_thread);
		if (!bcf_sr_add_reader(sr, fn)) {
			fprintf(stderr, "Error: failed to open VCF file %s: %s\n", fn, bcf_sr_strerror(sr->errnum));
			ret = 1;
			goto end;
		}
	} else {
		fprintf(stderr, "[M::%s] Using index to read only the SNP positions\n", __func__);
	}

	hdr = bcf_sr_get_header(sr, 0);
	if (sample_idx < 0 || sample_idx >= bcf_hdr_nsamples(hdr)) {
		fprintf(stderr, "Error: sample index %d out of range (VCF has %d samples)\n",
		        sample_idx, bcf_hdr_nsamples(hdr));
		ret = 1;
		goto end;
	}

	while (bcf_sr_next_line(sr)) {
		int lo, hi, k;
		rec = bcf_sr_get_line(sr, 0);

		// Locate the patterns on this record's contig (contigs change rarely)
		if (rec->rid != cur_rid) {
			const char *chr = bcf_hdr_id2name(hdr, rec->rid);
			cur_rid = rec->rid, gb = ge = 0;
			for (k = 0; k < si->n_grp; ++k)
				if (strcmp(si->grp[k].chr, chr) == 0) { gb = si->grp[k].beg, ge = si->grp[k].end; break; }
		}
		if (gb == ge) continue;

		// Binary search for the first pattern at this position
		lo = gb, hi = ge;
		while (lo < hi) {
			int mid = lo + ((hi - lo) >> 1);
			if (db->a[si->ord[mid]].start < rec->pos) lo = mid + 1;
			else hi = mid;
		}
		// Every SNP this record overlaps (deletions span several) is not hom-ref
		for (k = lo; k < ge && db->a[si->ord[k]].start < rec->pos + rec->rlen; ++k)
			db->a[si->ord[k]].seen = 1;
		if (lo == ge || db->a[si->ord[lo]].start != rec->pos) continue;
		int pat_idx = si->ord[lo];

		bcf_unpack(rec, BCF_UN_STR);

		// Check if this is a SNP
		if (rec->n_allele != 2) continue;
		if (strlen(rec->d.allele[0]) != 1 || strlen(rec->d.allele[1]) != 1) continue;

		// Verify alleles match pattern
		if (rec->d.allele[0][0] != db->a[pat_idx].ref ||
		    rec->d.allele[1][0] != db->a[pat_idx].alt) continue;

		// Get genotype (GT)
		int ngt = bcf_get_genotypes(hdr, rec, &gt_arr, &ngt_arr);
		if (ngt <= 0) continue;

		int sample_offset = sample_idx * 2;
		if (sample_offset + 1 >= ngt) continue;

		int allele1 = bcf_gt_allele(gt_arr[sample_offset]);
		int allele2 = bcf_gt_allele(gt_arr[sample_offset + 1]);

		// Skip missing genotypes
		if (allele1 < 0 || allele2 < 0) continue;

		// Get depth (DP or AD)
		int depth = 0;
		int ref_depth = 0, alt_depth = 0;

		// Try to get allele depth (AD)
		int nad = bcf_get_format_int32(hdr, rec, "AD", &ad_arr, &nad_arr);
		if (nad > 0) {
			int n_alleles = rec->n_allele;
			int offset = sample_idx * n_alleles;
			if (offset + 1 < nad && ad_arr[offset] != bcf_int32_missing &&
			    ad_arr[offset + 1] != bcf_int32_missing) {
				ref_depth = ad_arr[offset];
				alt_depth = ad_arr[offset + 1];
				depth = ref_depth + alt_depth;
			}
		}

		// If AD not available, try DP and estimate from genotype
		if (depth == 0) {
			int ndp = bcf_get_format_int32(hdr, rec, "DP", &dp_arr, &ndp_arr);
			if (ndp > 0 && sample_idx < ndp && dp_arr[sample_idx] != bcf_int32_missing) {
				depth = dp_arr[sample_idx];

				// Estimate allele counts from genotype
				if (allele1 == 0 && allele2 == 0) {
					// 0/0 - homozygous reference
					ref_depth = depth;
					alt_depth = 0;
				} else if (allele1 == 1 && allele2 == 1) {
					// 1/1 - homozygous alternative
					ref_depth = 0;
					alt_depth = depth;
				} else {
					// 0/1 or 1/0 - heterozygous (assume 50/50)
					ref_depth = depth / 2;
					alt_depth = depth - ref_depth;
				}
			}
		}

		// Apply minimum depth filter
		if (depth < min_depth) continue;

		// Update counts of every pattern at this position with these alleles
		for (k = lo; k < ge && db->a[si->ord[k]].start == rec->pos; ++k) {
			pattern_t *p = &db->a[si->ord[k]];
			if (p->ref != db->a[pat_idx].ref || p->alt != db->a[pat_idx].alt) continue;
			p->ref_count = ref_depth;
			p->alt_count = alt_depth;
		}
	}
	if (sr->errnum) {
		fprintf(stderr, "Error: failed reading %s: %s\n", fn, bcf_sr_strerror(sr->errnum));
		ret = 1;
	}

end:
	free(gt_arr);
	free(dp_arr);
	free(ad_arr);
	free(regions);
	site_index_destroy(si);
	bcf_sr_destroy(sr);
	return ret;
}

static int cmp_u32(const void *a, const void *b)
{
	uint32_t x = *(const uint32_t*)a, y = *(const uint32_t*)b;
	return x < y ? -1 : x > y;
}

// Variant-only VCFs (e.g. GIAB benchmarks) have no record at hom-ref sites.
// SNPs inside the confident regions of bed_fn without any overlapping record
// are set to hom-ref with depth homref_depth (<= 0: median depth of the
// SNPs that did get counts). Returns the number of SNPs set, -1 on error.
int infer_homref(pattern_db_t *db, const char *bed_fn, int homref_depth)
{
	regidx_t *idx = regidx_init(bed_fn, regidx_parse_bed, NULL, 0, NULL);
	int i, n = 0;
	if (!idx) {
		fprintf(stderr, "Error: failed to read BED file %s\n", bed_fn);
		return -1;
	}
	if (homref_depth <= 0) {
		uint32_t *d = (uint32_t*)malloc((db->n > 0 ? db->n : 1) * sizeof(uint32_t));
		int m = 0;
		for (i = 0; i < db->n; ++i)
			if (db->a[i].ref_count + db->a[i].alt_count > 0)
				d[m++] = db->a[i].ref_count + db->a[i].alt_count;
		if (m > 0) {
			qsort(d, m, sizeof(uint32_t), cmp_u32);
			homref_depth = d[m / 2];
		} else {
			homref_depth = 30;
			fprintf(stderr, "[M::%s] Warning: no SNPs with depth to take a median from, using %d\n", __func__, homref_depth);
		}
		free(d);
	}
	for (i = 0; i < db->n; ++i) {
		pattern_t *p = &db->a[i];
		if (p->seen || p->ref_count + p->alt_count > 0) continue;
		if (regidx_overlap(idx, p->chr, p->start, p->start, NULL) <= 0) continue;
		p->ref_count = homref_depth;
		p->alt_count = 0;
		++n;
	}
	regidx_destroy(idx);
	fprintf(stderr, "[M::%s] Set %d SNPs without a VCF record inside %s to hom-ref (depth %d)\n",
	        __func__, n, bed_fn, homref_depth);
	return n;
}

int main(int argc, char *argv[])
{
	int c, i, sample_idx = 0, min_depth = 1, n_thread = 4, homref_depth = 0;
	char *pattern_fn = 0, *out_fn = 0, *vcf_fn = 0, *bed_fn = 0;
	pattern_db_t *db;
	FILE *out_fp;
	uint64_t total_ref = 0, total_alt = 0;
	double avg_depth;
	ketopt_t o = KETOPT_INIT;
	
	while ((c = ketopt(&o, argc, argv, 1, "p:o:v:s:d:t:b:D:", 0)) >= 0) {
		if (c == 'p') pattern_fn = o.arg;
		else if (c == 'o') out_fn = o.arg;
		else if (c == 'v') vcf_fn = o.arg;
		else if (c == 's') sample_idx = atoi(o.arg);
		else if (c == 'd') min_depth = atoi(o.arg);
		else if (c == 't') n_thread = atoi(o.arg);
		else if (c == 'b') bed_fn = o.arg;
		else if (c == 'D') homref_depth = atoi(o.arg);
	}
	
	if (!pattern_fn || !out_fn || !vcf_fn) {
		fprintf(stderr, "Usage: vcf-vaf-counter [options] -p <patterns.txt> -v <input.vcf> -o <output.vaf>\n");
		fprintf(stderr, "Options:\n");
		fprintf(stderr, "  -p FILE   input pattern file\n");
		fprintf(stderr, "  -v FILE   input VCF/BCF file\n");
		fprintf(stderr, "  -o FILE   output VAF file\n");
		fprintf(stderr, "  -s INT    sample index (0-based) [%d]\n", sample_idx);
		fprintf(stderr, "  -d INT    minimum depth [%d]\n", min_depth);
		fprintf(stderr, "  -t INT    number of decompression threads [%d]\n", n_thread);
		fprintf(stderr, "  -b FILE   BED of confidently called regions (e.g. GIAB benchmark BED): SNPs inside\n"
		                "            it without a VCF record are counted as hom-ref\n");
		fprintf(stderr, "  -D INT    depth assigned to such hom-ref SNPs [median depth of counted SNPs]\n");
		return 1;
	}
	
	fprintf(stderr, "[M::%s] Loading patterns...\n", __func__);
	db = load_patterns(pattern_fn);
	if (!db) {
		fprintf(stderr, "Error: failed to load pattern file\n");
		return 1;
	}
	fprintf(stderr, "[M::%s] Loaded %d patterns\n", __func__, db->n);
	
	fprintf(stderr, "[M::%s] Processing VCF file...\n", __func__);
	if (process_vcf(vcf_fn, db, sample_idx, min_depth, n_thread) != 0) {
		pattern_db_destroy(db);
		return 1;
	}
	if (bed_fn && infer_homref(db, bed_fn, homref_depth) < 0) {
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
		        p->chr, p->start, p->rsid, p->ref, p->alt,
		        p->ref_count, p->alt_count, total, vaf);
	}
	
	fclose(out_fp);
	fprintf(stderr, "[M::%s] Done. Average depth: %.2f\n", __func__, avg_depth);
	
	pattern_db_destroy(db);
	
	return 0;
}
