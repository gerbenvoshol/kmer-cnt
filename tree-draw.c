/*
 * tree-draw: draw the sample tree from correlation-matrix.
 *
 * Input is a Newick tree (correlation-matrix -t writes <output>.tree) or a
 * correlation matrix (.corr), which is clustered with UPGMA here. If a .tree
 * file does not exist, the .corr file with the same base name is used.
 *
 * The tree is drawn as text on stdout and, with -o, as an SVG image. The axis
 * shows the correlation at which samples merge (r = 1 - 2 x height); groups
 * merging at r >= the threshold (-t) are listed as matched groups.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "ketopt.h"
#include "tree.h"

static char *read_file(const char *fn)
{
	FILE *fp = fopen(fn, "rb");
	char *buf;
	long l;
	if (!fp) return 0;
	fseek(fp, 0, SEEK_END);
	l = ftell(fp);
	fseek(fp, 0, SEEK_SET);
	buf = (char*)malloc(l + 1);
	if (fread(buf, 1, l, fp) != (size_t)l) { free(buf); fclose(fp); return 0; }
	buf[l] = 0;
	fclose(fp);
	return buf;
}

static int file_exists(const char *fn)
{
	FILE *fp = fopen(fn, "r");
	if (fp) fclose(fp);
	return fp != 0;
}

static int ends_with(const char *s, const char *suf)
{
	size_t l = strlen(s), m = strlen(suf);
	return l >= m && strcmp(s + l - m, suf) == 0;
}

// Parse a correlation-matrix .corr file and cluster it
static tree_t *tree_from_corr(char *text, const char **err)
{
	char **names = 0, *line, *save = 0, *tok, *save2;
	double **dist = 0;
	int n = 0, row = 0, i, j;
	tree_t *t;

	line = strtok_r(text, "\n", &save);
	if (!line || strncmp(line, "Sample\t", 7) != 0) { *err = "not a correlation matrix"; return 0; }
	for (tok = strtok_r(line, "\t\r", &save2), tok = strtok_r(0, "\t\r", &save2); tok; tok = strtok_r(0, "\t\r", &save2)) {
		names = (char**)realloc(names, (n + 1) * sizeof(char*));
		names[n++] = tok;
	}
	if (n < 2) { *err = "need at least 2 samples"; free(names); return 0; }
	dist = (double**)calloc(n, sizeof(double*));
	while (row < n && (line = strtok_r(0, "\n", &save))) {
		dist[row] = (double*)malloc(n * sizeof(double));
		tok = strtok_r(line, "\t\r", &save2);  // row name
		for (j = 0; j < n; ++j) {
			tok = strtok_r(0, "\t\r", &save2);
			if (!tok) { *err = "correlation matrix row is too short"; goto fail; }
			dist[row][j] = 1.0 - atof(tok);
		}
		++row;
	}
	if (row < n) { *err = "correlation matrix has too few rows"; goto fail; }
	for (i = 0; i < n; ++i) dist[i][i] = 0.0;
	t = tree_upgma(n, names, dist);
	for (i = 0; i < n; ++i) free(dist[i]);
	free(dist); free(names);
	*err = 0;
	return t;
fail:
	for (i = 0; i < n; ++i) free(dist[i]);
	free(dist); free(names);
	return 0;
}

/**********
 * Layout *
 **********/

typedef struct {
	int n_leaf;
	int *order;     // leaves top to bottom
	double *y;      // row position per node (leaves 0..n_leaf-1)
	double *x;      // 0 (root) .. 1 (deepest leaf)
	double height;  // depth of the deepest leaf
} layout_t;

static void layout_rec(const tree_t *t, int v, layout_t *L)
{
	int c = t->a[v].first_child, first = -1, last = -1;
	if (c < 0) {
		L->y[v] = L->n_leaf;
		L->order[L->n_leaf++] = v;
		return;
	}
	for (; c >= 0; c = t->a[c].next_sibling) {
		layout_rec(t, c, L);
		if (first < 0) first = c;
		last = c;
	}
	L->y[v] = (L->y[first] + L->y[last]) / 2.0;
}

static layout_t *layout_tree(const tree_t *t)
{
	layout_t *L = (layout_t*)calloc(1, sizeof(layout_t));
	int i;
	L->order = (int*)malloc(t->n * sizeof(int));
	L->y = (double*)malloc(t->n * sizeof(double));
	L->x = (double*)malloc(t->n * sizeof(double));
	layout_rec(t, t->root, L);
	for (i = 0; i < t->n; ++i)
		if (t->a[i].first_child < 0 && t->a[i].depth > L->height) L->height = t->a[i].depth;
	for (i = 0; i < t->n; ++i)
		L->x[i] = L->height > 0 ? t->a[i].depth / L->height : (t->a[i].first_child < 0 ? 1.0 : 0.0);
	return L;
}

static void layout_destroy(layout_t *L)
{
	free(L->order); free(L->y); free(L->x); free(L);
}

// Correlation at which a node's samples merge (valid for UPGMA trees)
static inline double node_r(const layout_t *L, const tree_t *t, int v)
{
	return 1.0 - 2.0 * (L->height - t->a[v].depth);
}

// x position (0..1) of correlation r
static inline double r_to_x(const layout_t *L, double r)
{
	return L->height > 0 ? 1.0 - (1.0 - r) / 2.0 / L->height : 1.0;
}

/*****************
 * Matched groups *
 *****************/

static void collect_leaves(const tree_t *t, int v, int *out, int *n)
{
	int c = t->a[v].first_child;
	if (c < 0) { out[(*n)++] = v; return; }
	for (; c >= 0; c = t->a[c].next_sibling) collect_leaves(t, c, out, n);
}

static void print_groups_rec(const tree_t *t, const layout_t *L, int v, double thr, int *buf, int *n_group)
{
	int c;
	if (t->a[v].first_child < 0) return;
	if (node_r(L, t, v) >= thr - 1e-9) {
		int n = 0, i;
		collect_leaves(t, v, buf, &n);
		printf("  group %d (r >= %.4f):", ++*n_group, node_r(L, t, v));
		for (i = 0; i < n; ++i) printf(" %s", t->a[buf[i]].name ? t->a[buf[i]].name : "?");
		printf("\n");
		return;
	}
	for (c = t->a[v].first_child; c >= 0; c = t->a[c].next_sibling)
		print_groups_rec(t, L, c, thr, buf, n_group);
}

/********
 * Text *
 ********/

static void draw_text(const tree_t *t, const layout_t *L, int width, int has_r, double thr)
{
	int rows = 2 * L->n_leaf - 1, i, r, v;
	int *col = (int*)malloc(t->n * sizeof(int)), *row = (int*)malloc(t->n * sizeof(int));
	char **grid = (char**)malloc(rows * sizeof(char*));
	int thr_col = -1;

	for (r = 0; r < rows; ++r) {
		grid[r] = (char*)malloc(width + 1);
		memset(grid[r], ' ', width);
		grid[r][width] = 0;
	}
	for (v = 0; v < t->n; ++v) {
		col[v] = (int)(L->x[v] * (width - 1) + 0.5);
		row[v] = (int)(2 * L->y[v] + 0.5);
	}
	if (has_r && thr > 0) {
		double x = r_to_x(L, thr);
		if (x >= 0 && x <= 1) thr_col = (int)(x * (width - 1) + 0.5);
	}
	if (thr_col >= 0)
		for (r = 0; r < rows; ++r) grid[r][thr_col] = ':';
	// Horizontal branches first, then the vertical bars on top of them, so a
	// branch never hides the bar of the cluster it leads to
	for (v = 0; v < t->n; ++v) {
		int c, x;
		for (c = t->a[v].first_child; c >= 0; c = t->a[c].next_sibling)
			for (x = col[v] + 1; x <= col[c]; ++x)
				grid[row[c]][x] = '-';
	}
	for (v = 0; v < t->n; ++v) {
		int c, first = -1, last = -1;
		if (t->a[v].first_child < 0) continue;
		for (c = t->a[v].first_child; c >= 0; c = t->a[c].next_sibling) {
			if (first < 0) first = c;
			last = c;
		}
		for (r = row[first]; r <= row[last]; ++r) grid[r][col[v]] = '|';
		for (c = t->a[v].first_child; c >= 0; c = t->a[c].next_sibling)
			grid[row[c]][col[v]] = '+';
	}
	for (i = 0; i < L->n_leaf; ++i) {  // dotted leader from a shallow leaf to its label
		int x;
		v = L->order[i];
		for (x = col[v] + 1; x < width; ++x)
			if (grid[row[v]][x] == ' ' || grid[row[v]][x] == ':') grid[row[v]][x] = '.';
	}

	for (r = 0; r < rows; ++r) {
		int end = width;
		const char *label = "";
		for (i = 0; i < L->n_leaf; ++i)
			if (row[L->order[i]] == r) { label = t->a[L->order[i]].name ? t->a[L->order[i]].name : "?"; break; }
		if (!*label) while (end > 0 && grid[r][end - 1] == ' ') --end;
		printf("  %.*s%s%s\n", end, grid[r], *label ? " " : "", label);
	}

	if (has_r) {  // correlation axis
		char *axis = (char*)malloc(width + 1), *lab = (char*)malloc(width + 16);
		int k;
		memset(axis, '-', width); axis[width] = 0;
		memset(lab, ' ', width + 15); lab[width + 15] = 0;
		for (k = 0; k <= 4; ++k) {
			int x = (int)(k / 4.0 * (width - 1) + 0.5), p;
			double rv = 1.0 - 2.0 * L->height * (1.0 - k / 4.0);
			char s[16];
			axis[x] = '+';
			snprintf(s, sizeof(s), "%.2f", rv);
			p = x - (int)strlen(s) / 2;
			if (p < 0) p = 0;
			if (p + (int)strlen(s) > width + 15) p = width + 15 - (int)strlen(s);
			memcpy(lab + p, s, strlen(s));
		}
		if (thr_col >= 0) axis[thr_col] = '^';
		printf("  %s\n  %s\n", axis, lab);
		printf("  r = correlation at which samples join");
		if (thr_col >= 0) printf("; ':' / '^' = match threshold r = %.2f", thr);
		printf("\n");
		free(axis);
		free(lab);
	}
	for (r = 0; r < rows; ++r) free(grid[r]);
	free(grid); free(col); free(row);
}

/*******
 * SVG *
 *******/

static void svg_text(FILE *fp, const char *s)
{
	for (; *s; ++s) {
		if (*s == '<') fputs("&lt;", fp);
		else if (*s == '>') fputs("&gt;", fp);
		else if (*s == '&') fputs("&amp;", fp);
		else if (*s == '"') fputs("&quot;", fp);
		else fputc(*s, fp);
	}
}

static int draw_svg(const char *fn, const char *title, const tree_t *t, const layout_t *L, int has_r, double thr)
{
	const double row_h = 26, mt = 50, ml = 50, tree_w = 560;
	double mb = has_r ? 70 : 20, label_w = 0, W, H;
	FILE *fp = fopen(fn, "w");
	int v, i, k;

	if (!fp) return 1;
	for (i = 0; i < L->n_leaf; ++i) {
		const char *s = t->a[L->order[i]].name;
		double w = s ? strlen(s) * 8.0 : 8.0;
		if (w > label_w) label_w = w;
	}
	W = ml + tree_w + 12 + label_w + 30;
	H = mt + (L->n_leaf - 1) * row_h + mb + 10;
#define X(v) (ml + L->x[v] * tree_w)
#define Y(v) (mt + L->y[v] * row_h)
	fprintf(fp, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"%.0f\" height=\"%.0f\" viewBox=\"0 0 %.0f %.0f\" "
	        "font-family=\"Helvetica, Arial, sans-serif\">\n", W, H, W, H);
	fprintf(fp, "<rect width=\"100%%\" height=\"100%%\" fill=\"white\"/>\n");
	fprintf(fp, "<text x=\"%.0f\" y=\"24\" font-size=\"15\" font-weight=\"bold\">", ml);
	svg_text(fp, title);
	fprintf(fp, "</text>\n");

	if (has_r && thr > 0) {
		double x = r_to_x(L, thr);
		if (x >= 0 && x <= 1) {
			double px = ml + x * tree_w;
			fprintf(fp, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"#c0392b\" stroke-width=\"1\" stroke-dasharray=\"4 3\"/>\n",
			        px, mt - 14, px, mt + (L->n_leaf - 1) * row_h + 10);
			fprintf(fp, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"11\" fill=\"#c0392b\" text-anchor=\"middle\">match r = %.2f</text>\n",
			        px, mt - 18, thr);
		}
	}

	fprintf(fp, "<g stroke=\"#222\" stroke-width=\"1.6\" fill=\"none\" stroke-linecap=\"square\">\n");
	for (v = 0; v < t->n; ++v) {
		int c, first = -1, last = -1;
		if (t->a[v].first_child < 0) continue;
		for (c = t->a[v].first_child; c >= 0; c = t->a[c].next_sibling) {
			if (first < 0) first = c;
			last = c;
			fprintf(fp, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\"/>\n", X(v), Y(c), X(c), Y(c));
		}
		fprintf(fp, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\"/>\n", X(v), Y(first), X(v), Y(last));
	}
	fprintf(fp, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\"/>\n", X(t->root) - 10, Y(t->root), X(t->root), Y(t->root));
	fprintf(fp, "</g>\n");

	if (has_r) {  // correlation at each merge
		fprintf(fp, "<g font-size=\"10\" fill=\"#666\" text-anchor=\"end\">\n");
		for (v = 0; v < t->n; ++v)
			if (t->a[v].first_child >= 0)
				fprintf(fp, "<text x=\"%.1f\" y=\"%.1f\">%.3f</text>\n", X(v) - 4, Y(v) - 4, node_r(L, t, v));
		fprintf(fp, "</g>\n");
	}

	fprintf(fp, "<g font-size=\"13\" fill=\"#111\">\n");
	for (i = 0; i < L->n_leaf; ++i) {
		v = L->order[i];
		fprintf(fp, "<text x=\"%.1f\" y=\"%.1f\">", X(v) + 8, Y(v) + 4.5);
		svg_text(fp, t->a[v].name ? t->a[v].name : "?");
		fprintf(fp, "</text>\n");
	}
	fprintf(fp, "</g>\n");

	if (has_r) {
		double ya = mt + (L->n_leaf - 1) * row_h + 24;
		fprintf(fp, "<g stroke=\"#444\" stroke-width=\"1\">\n<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\"/>\n",
		        ml, ya, ml + tree_w, ya);
		for (k = 0; k <= 4; ++k)
			fprintf(fp, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\"/>\n",
			        ml + k / 4.0 * tree_w, ya, ml + k / 4.0 * tree_w, ya + 5);
		fprintf(fp, "</g>\n<g font-size=\"11\" fill=\"#444\" text-anchor=\"middle\">\n");
		for (k = 0; k <= 4; ++k)
			fprintf(fp, "<text x=\"%.1f\" y=\"%.1f\">%.2f</text>\n", ml + k / 4.0 * tree_w, ya + 18,
			        1.0 - 2.0 * L->height * (1.0 - k / 4.0));
		fprintf(fp, "<text x=\"%.1f\" y=\"%.1f\">correlation r at which samples join</text>\n</g>\n",
		        ml + tree_w / 2, ya + 38);
	}
	fprintf(fp, "</svg>\n");
#undef X
#undef Y
	return fclose(fp) != 0;
}

int main(int argc, char *argv[])
{
	int c, width = 60, has_r = 1, from_corr = 0, i, ret = 0;
	double thr = 0.95;
	char *svg_fn = 0, *in_fn, *text, *use_fn;
	const char *err = 0;
	tree_t *t = 0;
	layout_t *L;
	ketopt_t o = KETOPT_INIT;

	while ((c = ketopt(&o, argc, argv, 1, "o:w:t:", 0)) >= 0) {
		if (c == 'o') svg_fn = o.arg;
		else if (c == 'w') width = atoi(o.arg);
		else if (c == 't') thr = atof(o.arg);
	}
	if (argc - o.ind != 1) {
		fprintf(stderr, "Usage: tree-draw [options] <samples.tree | samples.corr>\n");
		fprintf(stderr, "Options:\n");
		fprintf(stderr, "  -o FILE    also write the tree as an SVG image\n");
		fprintf(stderr, "  -w INT     width of the text drawing [%d]\n", width);
		fprintf(stderr, "  -t FLOAT   match threshold to mark and to list groups at; 0 = none [%.2f]\n", thr);
		fprintf(stderr, "\nA .tree file is the Newick tree from correlation-matrix -t. A .corr file is\n"
		                "clustered with UPGMA. If <samples.tree> does not exist, <samples.corr> is used.\n");
		return 1;
	}
	if (width < 10) width = 10;
	in_fn = argv[o.ind];

	// A missing .tree file falls back to the .corr file next to it
	use_fn = strdup(in_fn);
	if (!file_exists(use_fn) && ends_with(use_fn, ".tree")) {
		char *alt = strdup(in_fn);
		strcpy(alt + strlen(alt) - 5, ".corr");
		if (file_exists(alt)) {
			fprintf(stderr, "[M::%s] %s does not exist, building the tree from %s\n", __func__, in_fn, alt);
			free(use_fn);
			use_fn = alt;
		} else free(alt);
	}
	text = read_file(use_fn);
	if (!text) {
		fprintf(stderr, "Error: cannot read %s", use_fn);
		if (ends_with(in_fn, ".tree")) fprintf(stderr, " (and no .corr file with the same name)");
		fprintf(stderr, "\n");
		free(use_fn);
		return 1;
	}

	if (strncmp(text, "Sample\t", 7) == 0) {
		t = tree_from_corr(text, &err);
		from_corr = 1;
	} else if (strncmp(text, "# Simple dendrogram", 19) == 0) {
		err = "this .tree file is in the old cluster-list format; rerun correlation-matrix -t, or pass the .corr file";
	} else {
		t = tree_read_newick(text, &err);
		// A Newick tree without branch lengths has no correlation scale
		if (t) {
			int any = 0;
			for (i = 0; i < t->n; ++i) if (i != t->root && t->a[i].length != 1.0) any = 1;
			if (!any) has_r = 0;
		}
	}
	free(text);
	if (!t) {
		fprintf(stderr, "Error: %s: %s\n", use_fn, err);
		free(use_fn);
		return 1;
	}

	L = layout_tree(t);
	printf("Sample tree from %s (%d samples%s)\n\n", use_fn, L->n_leaf,
	       from_corr ? ", UPGMA on distance 1 - r" : "");
	draw_text(t, L, width, has_r, thr);
	if (has_r && thr > 0) {
		int *buf = (int*)malloc(t->n * sizeof(int)), n_group = 0;
		printf("\nGroups joining at r >= %.2f (likely the same individual):\n", thr);
		print_groups_rec(t, L, t->root, thr, buf, &n_group);
		if (n_group == 0) printf("  none\n");
		free(buf);
	}
	if (svg_fn) {
		if (draw_svg(svg_fn, use_fn, t, L, has_r, thr) != 0) {
			fprintf(stderr, "Error: cannot write %s\n", svg_fn);
			ret = 1;
		} else fprintf(stderr, "[M::%s] SVG written to %s\n", __func__, svg_fn);
	}
	layout_destroy(L);
	tree_destroy(t);
	free(use_fn);
	return ret;
}
