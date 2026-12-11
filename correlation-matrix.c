#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <errno.h>
#include "ketopt.h"
#include "tree.h"

#define MAX_SAMPLES 1000
#define MAX_SNPS 100000
#define MAX_LINE 4096

typedef struct {
	char name[256];
	double *vaf;    // VAF values for each SNP
	int *depth;     // Depth (total count) for each SNP
	int n_snps;
} sample_t;

typedef struct {
	char chr[256];
	int pos;
	char rsid[256];
} snp_info_t;

// Read VAF file and populate sample data
int load_vaf_file(const char *fn, sample_t *sample, snp_info_t *snps, int *n_snps)
{
	FILE *fp;
	char line[MAX_LINE];
	int i = 0;
	
	fp = fopen(fn, "r");
	if (!fp) return 0;
	
	// Extract sample name from filename
	const char *base = strrchr(fn, '/');
	if (base) base++;
	else base = fn;
	strncpy(sample->name, base, 255);
	sample->name[255] = '\0';
	
	// Remove .vaf extension if present
	char *ext = strstr(sample->name, ".vaf");
	if (ext) *ext = '\0';
	
	sample->vaf = (double*)malloc(MAX_SNPS * sizeof(double));
	sample->depth = (int*)malloc(MAX_SNPS * sizeof(int));
	if (!sample->vaf || !sample->depth) {
		free(sample->vaf);
		free(sample->depth);
		fclose(fp);
		return 0;
	}
	sample->n_snps = 0;
	
	while (fgets(line, MAX_LINE, fp)) {
		if (line[0] == '#') continue; // skip header/comment
		if (strncmp(line, "CHR", 3) == 0) continue; // skip column header
		
		char chr[256], rsid[256], ref, alt;
		int pos, ref_count, alt_count, total_count;
		double vaf;
		
		if (sscanf(line, "%255s\t%d\t%255s\t%c\t%c\t%d\t%d\t%d\t%lf",
		           chr, &pos, rsid, &ref, &alt,
		           &ref_count, &alt_count, &total_count, &vaf) == 9) {
			
			// Check bounds
			if (i >= MAX_SNPS) {
				fprintf(stderr, "Warning: too many SNPs (max %d), truncating\n", MAX_SNPS);
				break;
			}
			
			// Store SNP info (only once, from first file)
			if (*n_snps == i) {
				strcpy(snps[i].chr, chr);
				snps[i].pos = pos;
				strcpy(snps[i].rsid, rsid);
				(*n_snps)++;
			}
			
			sample->vaf[i] = vaf;
			sample->depth[i] = total_count;
			i++;
		}
	}
	
	sample->n_snps = i;
	fclose(fp);
	return 1;
}

// Calculate depth-aware Pearson correlation coefficient
// Only include SNPs with sufficient depth in both samples
double pearson_correlation_depth_aware(double *x, int *depth_x, double *y, int *depth_y, int n, int min_snps, int min_depth)
{
	int i, valid_count = 0;
	double sum_x = 0, sum_y = 0, sum_xy = 0;
	double sum_x2 = 0, sum_y2 = 0;
	double mean_x, mean_y, numerator, denom_x, denom_y;
	
	// First pass: count valid SNPs with sufficient depth
	for (i = 0; i < n; ++i) {
		if (depth_x[i] >= min_depth && depth_y[i] >= min_depth) {
			valid_count++;
		}
	}
	
	// Require minimum number of valid SNPs (default 20, like NGSCheckMate)
	if (valid_count < min_snps) return 0.0;
	
	// Calculate means using only valid SNPs
	for (i = 0; i < n; ++i) {
		if (depth_x[i] >= min_depth && depth_y[i] >= min_depth) {
			sum_x += x[i];
			sum_y += y[i];
		}
	}
	mean_x = sum_x / valid_count;
	mean_y = sum_y / valid_count;
	
	// Calculate correlation using only valid SNPs
	for (i = 0; i < n; ++i) {
		if (depth_x[i] >= min_depth && depth_y[i] >= min_depth) {
			double dx = x[i] - mean_x;
			double dy = y[i] - mean_y;
			sum_xy += dx * dy;
			sum_x2 += dx * dx;
			sum_y2 += dy * dy;
		}
	}
	
	numerator = sum_xy;
	denom_x = sqrt(sum_x2);
	denom_y = sqrt(sum_y2);
	
	// Handle division by zero with small epsilon (like NGSCheckMate)
	if (denom_x < 1e-10 || denom_y < 1e-10) {
		return numerator / (sqrt(sum_x2 * sum_y2) + 0.00001);
	}
	
	return numerator / (denom_x * denom_y);
}

// Calculate distance matrix using depth-aware Pearson correlation
void calculate_correlation_matrix(sample_t *samples, int n_samples, double **corr_matrix, int min_snps, int min_depth)
{
	int i, j;
	
	for (i = 0; i < n_samples; ++i) {
		corr_matrix[i][i] = 1.0; // self-correlation is 1
		for (j = i + 1; j < n_samples; ++j) {
			double r = pearson_correlation_depth_aware(
				samples[i].vaf, samples[i].depth,
				samples[j].vaf, samples[j].depth,
				samples[i].n_snps, min_snps, min_depth);
			corr_matrix[i][j] = r;
			corr_matrix[j][i] = r; // symmetric
		}
	}
}

// Write the UPGMA tree of the samples (distance = 1 - r) in Newick format.
// Returns 0 on success.
int write_tree(const char *fn, sample_t *samples, int n_samples, double **corr_matrix, int overwrite)
{
	FILE *fp;
	tree_t *t;
	char **names = (char**)malloc(n_samples * sizeof(char*));
	double **dist = (double**)malloc(n_samples * sizeof(double*));
	int i, j, ret = 0;

	for (i = 0; i < n_samples; ++i) {
		names[i] = samples[i].name;
		dist[i] = (double*)malloc(n_samples * sizeof(double));
		for (j = 0; j < n_samples; ++j)
			dist[i][j] = i == j ? 0.0 : 1.0 - corr_matrix[i][j];
	}
	t = tree_upgma(n_samples, names, dist);

	fp = fopen(fn, overwrite ? "w" : "wx");  // "x": fail if the file exists
	if (!fp) {
		if (!overwrite && errno == EEXIST)
			fprintf(stderr, "Error: tree file %s already exists; use -f to overwrite it\n", fn);
		else {
			fprintf(stderr, "Error: cannot create tree file %s: ", fn);
			perror(0);
		}
		ret = 1;
	} else {
		tree_write_newick(fp, t);
		if (fclose(fp) != 0) {
			fprintf(stderr, "Error: failed to write tree file %s\n", fn);
			ret = 1;
		}
	}
	tree_destroy(t);
	for (i = 0; i < n_samples; ++i) free(dist[i]);
	free(dist);
	free(names);
	return ret;
}

int main(int argc, char *argv[])
{
	int c, i, j;
	char *out_fn = 0;
	int build_tree_flag = 0, overwrite = 0;
	char *tree_fn = 0;
	char *mode = NULL;
	int min_snps = 20;   // Minimum SNPs required for correlation (like NGSCheckMate)
	int min_depth = 1;   // Minimum depth per SNP (configurable for matched vs unmatched)
	int custom_min_snps = 0, custom_min_depth = 0;
	sample_t *samples;
	snp_info_t *snps;
	int n_samples, n_snps = 0;
	double **corr_matrix;
	FILE *out_fp;
	ketopt_t o = KETOPT_INIT;
	
	while ((c = ketopt(&o, argc, argv, 1, "o:tfm:d:M:", 0)) >= 0) {
		if (c == 'o') out_fn = o.arg;
		else if (c == 't') build_tree_flag = 1;
		else if (c == 'f') overwrite = 1;
		else if (c == 'm') { min_snps = atoi(o.arg); custom_min_snps = 1; }
		else if (c == 'd') { min_depth = atoi(o.arg); custom_min_depth = 1; }
		else if (c == 'M') mode = o.arg;
	}
	
	// Apply preset modes if specified (unless overridden by -m/-d)
	if (mode) {
		if (strcmp(mode, "matched") == 0) {
			// Matched samples (same individual, replicates): stricter thresholds
			if (!custom_min_depth) min_depth = 5;   // Require higher depth
			if (!custom_min_snps) min_snps = 10;    // Can use fewer SNPs if high quality
			fprintf(stderr, "[M::%s] Using 'matched' mode: min_depth=%d, min_snps=%d\n", 
			        __func__, min_depth, min_snps);
		} else if (strcmp(mode, "unmatched") == 0 || strcmp(mode, "default") == 0) {
			// Unmatched/related samples: more lenient depth, more SNPs needed
			if (!custom_min_depth) min_depth = 1;   // Accept lower depth
			if (!custom_min_snps) min_snps = 20;    // Need more SNPs for confidence
			fprintf(stderr, "[M::%s] Using 'unmatched' mode: min_depth=%d, min_snps=%d\n", 
			        __func__, min_depth, min_snps);
		} else if (strcmp(mode, "strict") == 0) {
			// Strict mode: high confidence correlations only
			if (!custom_min_depth) min_depth = 10;  // High depth required
			if (!custom_min_snps) min_snps = 30;    // Many SNPs required
			fprintf(stderr, "[M::%s] Using 'strict' mode: min_depth=%d, min_snps=%d\n", 
			        __func__, min_depth, min_snps);
		} else {
			fprintf(stderr, "Error: unknown mode '%s'. Valid modes: matched, unmatched, strict\n", mode);
			return 1;
		}
	}
	
	n_samples = argc - o.ind;
	
	if (!out_fn || n_samples < 2) {
		fprintf(stderr, "Usage: correlation-matrix -o <output.corr> [-f] [-t] [-M MODE] [-m INT] [-d INT] <sample1.vaf> <sample2.vaf> [sample3.vaf ...]\n");
		fprintf(stderr, "Options:\n");
		fprintf(stderr, "  -o FILE    output correlation matrix file\n");
		fprintf(stderr, "  -t         also write a UPGMA tree in Newick format to <output>.tree\n");
		fprintf(stderr, "  -f         overwrite the output (and tree) file if it already exists\n");
		fprintf(stderr, "  -M MODE    preset mode: 'matched' (same individual, depth≥5, SNPs≥10),\n");
		fprintf(stderr, "                          'unmatched' (related/unrelated, depth≥1, SNPs≥20),\n");
		fprintf(stderr, "                          'strict' (high confidence, depth≥10, SNPs≥30)\n");
		fprintf(stderr, "  -m INT     minimum SNPs with sufficient depth required [%d]\n", min_snps);
		fprintf(stderr, "  -d INT     minimum depth per SNP [%d]\n", min_depth);
		fprintf(stderr, "\nNote: -m and -d override preset mode values\n");
		return 1;
	}
	
	// Output files are created if they do not exist; existing ones are only
	// replaced with -f. Check them all before any work, so nothing is written.
	if (!overwrite) {
		FILE *fp = fopen(out_fn, "r");
		if (fp) {
			fclose(fp);
			fprintf(stderr, "Error: output file %s already exists; use -f to overwrite it\n", out_fn);
			return 1;
		}
	}
	// Tree file: <output>.tree, replacing a trailing ".corr"
	if (build_tree_flag) {
		size_t l = strlen(out_fn);
		FILE *fp;
		tree_fn = (char*)malloc(l + 6);
		strcpy(tree_fn, out_fn);
		if (l > 5 && strcmp(tree_fn + l - 5, ".corr") == 0) tree_fn[l - 5] = '\0';
		strcat(tree_fn, ".tree");
		if (!overwrite && (fp = fopen(tree_fn, "r")) != 0) {
			fclose(fp);
			fprintf(stderr, "Error: tree file %s already exists; use -f to overwrite it\n", tree_fn);
			free(tree_fn);
			return 1;
		}
	}
	
	fprintf(stderr, "[M::%s] Loading %d VAF files...\n", __func__, n_samples);
	
	samples = (sample_t*)calloc(n_samples, sizeof(sample_t));
	snps = (snp_info_t*)calloc(MAX_SNPS, sizeof(snp_info_t));
	if (!samples || !snps) {
		fprintf(stderr, "Error: failed to allocate memory\n");
		return 1;
	}
	
	for (i = 0; i < n_samples; ++i) {
		if (!load_vaf_file(argv[o.ind + i], &samples[i], snps, &n_snps)) {
			fprintf(stderr, "Error: failed to load %s\n", argv[o.ind + i]);
			return 1;
		}
		fprintf(stderr, "[M::%s] Loaded %s: %d SNPs\n", __func__, samples[i].name, samples[i].n_snps);
	}
	
	fprintf(stderr, "[M::%s] Computing correlation matrix...\n", __func__);
	
	// Allocate correlation matrix
	corr_matrix = (double**)malloc(n_samples * sizeof(double*));
	if (!corr_matrix) {
		fprintf(stderr, "Error: failed to allocate correlation matrix\n");
		return 1;
	}
	for (i = 0; i < n_samples; ++i) {
		corr_matrix[i] = (double*)malloc(n_samples * sizeof(double));
		if (!corr_matrix[i]) {
			fprintf(stderr, "Error: failed to allocate correlation matrix row\n");
			return 1;
		}
	}
	
	calculate_correlation_matrix(samples, n_samples, corr_matrix, min_snps, min_depth);
	
	// Write correlation matrix
	fprintf(stderr, "[M::%s] Writing correlation matrix...\n", __func__);
	out_fp = fopen(out_fn, overwrite ? "w" : "wx");  // "x": fail if the file exists
	if (!out_fp) {
		if (!overwrite && errno == EEXIST)
			fprintf(stderr, "Error: output file %s already exists; use -f to overwrite it\n", out_fn);
		else {
			fprintf(stderr, "Error: cannot create output file %s: ", out_fn);
			perror(0);
		}
		return 1;
	}
	
	// Write header
	fprintf(out_fp, "Sample");
	for (i = 0; i < n_samples; ++i) {
		fprintf(out_fp, "\t%s", samples[i].name);
	}
	fprintf(out_fp, "\n");
	
	// Write matrix
	for (i = 0; i < n_samples; ++i) {
		fprintf(out_fp, "%s", samples[i].name);
		for (j = 0; j < n_samples; ++j) {
			fprintf(out_fp, "\t%.6f", corr_matrix[i][j]);
		}
		fprintf(out_fp, "\n");
	}
	
	fclose(out_fp);
	fprintf(stderr, "[M::%s] Correlation matrix written to %s\n", __func__, out_fn);
	
	// Build tree if requested
	if (build_tree_flag) {
		fprintf(stderr, "[M::%s] Building UPGMA tree...\n", __func__);
		if (write_tree(tree_fn, samples, n_samples, corr_matrix, overwrite) != 0) {
			free(tree_fn);
			return 1;
		}
		fprintf(stderr, "[M::%s] Tree (Newick format) written to %s; draw it with tree-draw\n", __func__, tree_fn);
		free(tree_fn);
	}
	
	// Free memory
	for (i = 0; i < n_samples; ++i) {
		free(samples[i].vaf);
		free(samples[i].depth);
		free(corr_matrix[i]);
	}
	free(corr_matrix);
	free(samples);
	free(snps);
	
	return 0;
}
