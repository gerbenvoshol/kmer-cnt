/*
 * tree.h: sample trees for correlation-matrix and tree-draw.
 *
 * - UPGMA clustering of a distance matrix (distance = 1 - r)
 * - Newick output and input
 *
 * Node heights are half the average-linkage distance at which clusters merge,
 * so the path length between two leaves equals their distance and a merge at
 * height h corresponds to correlation r = 1 - 2h.
 */
#ifndef TREE_H
#define TREE_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>

typedef struct {
	int first_child, next_sibling;  // -1 if none
	int parent;                     // -1 for the root
	double length;                  // branch length to the parent
	double depth;                   // distance from the root
	char *name;                     // leaf label (internal nodes: NULL or label)
} tnode_t;

typedef struct {
	int n, m, root;
	tnode_t *a;
} tree_t;

static inline int tree_new_node(tree_t *t)
{
	tnode_t *p;
	if (t->n == t->m) {
		t->m = t->m ? t->m << 1 : 16;
		t->a = (tnode_t*)realloc(t->a, t->m * sizeof(tnode_t));
	}
	p = &t->a[t->n];
	p->first_child = p->next_sibling = p->parent = -1;
	p->length = 0.0, p->depth = 0.0, p->name = 0;
	return t->n++;
}

static inline void tree_add_child(tree_t *t, int parent, int child)
{
	int *pp = &t->a[parent].first_child;
	while (*pp >= 0) pp = &t->a[*pp].next_sibling;
	*pp = child;
	t->a[child].parent = parent;
}

static inline void tree_destroy(tree_t *t)
{
	int i;
	if (!t) return;
	for (i = 0; i < t->n; ++i) free(t->a[i].name);
	free(t->a);
	free(t);
}

// Fill in depth for every node from the branch lengths (parents come before
// children is not guaranteed, so walk from the root)
static inline void tree_set_depth(tree_t *t)
{
	int *stack = (int*)malloc((t->n + 1) * sizeof(int)), sp = 0, c;
	t->a[t->root].depth = 0.0;
	stack[sp++] = t->root;
	while (sp > 0) {
		int v = stack[--sp];
		for (c = t->a[v].first_child; c >= 0; c = t->a[c].next_sibling) {
			t->a[c].depth = t->a[v].depth + t->a[c].length;
			stack[sp++] = c;
		}
	}
	free(stack);
}

/*
 * UPGMA on a full symmetric n x n distance matrix (not modified).
 */
static inline tree_t *tree_upgma(int n, char *const *names, double *const *dist)
{
	tree_t *t = (tree_t*)calloc(1, sizeof(tree_t));
	double **d = (double**)malloc(n * sizeof(double*));
	double *height = (double*)calloc(n > 0 ? 2 * (size_t)n : 1, sizeof(double));
	int *size = (int*)malloc(n * sizeof(int)), *node = (int*)malloc(n * sizeof(int));
	int *active = (int*)malloc(n * sizeof(int));
	int i, j, k, n_active = n;

	for (i = 0; i < n; ++i) {
		d[i] = (double*)malloc(n * sizeof(double));
		memcpy(d[i], dist[i], n * sizeof(double));
		node[i] = tree_new_node(t);
		t->a[node[i]].name = strdup(names[i]);
		size[i] = 1, active[i] = 1;
	}
	while (n_active > 1) {
		int bi = -1, bj = -1, v;
		double best = 0.0;
		for (i = 0; i < n; ++i) {
			if (!active[i]) continue;
			for (j = i + 1; j < n; ++j) {
				if (!active[j]) continue;
				if (bi < 0 || d[i][j] < best) best = d[i][j], bi = i, bj = j;
			}
		}
		v = tree_new_node(t);
		height[v] = best / 2.0;
		tree_add_child(t, v, node[bi]);
		tree_add_child(t, v, node[bj]);
		t->a[node[bi]].length = height[v] - height[node[bi]];
		t->a[node[bj]].length = height[v] - height[node[bj]];
		if (t->a[node[bi]].length < 0) t->a[node[bi]].length = 0;
		if (t->a[node[bj]].length < 0) t->a[node[bj]].length = 0;
		// Average linkage, weighted by cluster size
		for (k = 0; k < n; ++k) {
			if (!active[k] || k == bi || k == bj) continue;
			d[bi][k] = d[k][bi] = (size[bi] * d[bi][k] + size[bj] * d[bj][k]) / (size[bi] + size[bj]);
		}
		size[bi] += size[bj];
		node[bi] = v;
		active[bj] = 0;
		--n_active;
	}
	t->root = n > 0 ? node[0] : -1;
	for (i = 0; i < n; ++i) if (active[i]) t->root = node[i];
	if (t->root >= 0) tree_set_depth(t);

	for (i = 0; i < n; ++i) free(d[i]);
	free(d); free(height); free(size); free(node); free(active);
	return t;
}

/***********
 * Newick  *
 ***********/

static inline void newick_write_name(FILE *fp, const char *s)
{
	const char *p;
	int quote = 0;
	for (p = s; *p; ++p)
		if (strchr(" \t()[]':;,", *p)) quote = 1;
	if (!quote) { fputs(s, fp); return; }
	fputc('\'', fp);
	for (p = s; *p; ++p) {
		if (*p == '\'') fputc('\'', fp);  // '' escapes a quote
		fputc(*p, fp);
	}
	fputc('\'', fp);
}

static inline void newick_write_node(FILE *fp, const tree_t *t, int v)
{
	int c = t->a[v].first_child;
	if (c >= 0) {
		fputc('(', fp);
		for (; c >= 0; c = t->a[c].next_sibling) {
			newick_write_node(fp, t, c);
			if (t->a[c].next_sibling >= 0) fputc(',', fp);
		}
		fputc(')', fp);
	}
	if (t->a[v].name) newick_write_name(fp, t->a[v].name);
	if (v != t->root) fprintf(fp, ":%.6f", t->a[v].length);
}

static inline void tree_write_newick(FILE *fp, const tree_t *t)
{
	if (t->root >= 0) newick_write_node(fp, t, t->root);
	fputs(";\n", fp);
}

typedef struct {
	const char *s;
	int has_length;
	const char *err;
} newick_parser_t;

static inline void newick_skip(newick_parser_t *p)
{
	for (;;) {
		while (isspace((unsigned char)*p->s)) ++p->s;
		if (*p->s == '[') {  // comment
			while (*p->s && *p->s != ']') ++p->s;
			if (*p->s) ++p->s;
		} else break;
	}
}

static inline char *newick_read_label(newick_parser_t *p)
{
	char *buf = (char*)malloc(strlen(p->s) + 1);
	int l = 0;
	newick_skip(p);
	if (*p->s == '\'') {
		++p->s;
		while (*p->s) {
			if (*p->s == '\'') {
				if (p->s[1] == '\'') { buf[l++] = '\''; p->s += 2; continue; }
				++p->s;
				break;
			}
			buf[l++] = *p->s++;
		}
	} else {
		// Underscores are kept as they are: sample names often contain them
		while (*p->s && !strchr("()[]':;,", *p->s) && !isspace((unsigned char)*p->s))
			buf[l++] = *p->s++;
	}
	buf[l] = 0;
	if (l == 0) { free(buf); return 0; }
	return buf;
}

static inline int newick_read_node(newick_parser_t *p, tree_t *t)
{
	int v = tree_new_node(t);
	newick_skip(p);
	if (*p->s == '(') {
		++p->s;
		for (;;) {
			int c = newick_read_node(p, t);
			if (c < 0) return -1;
			tree_add_child(t, v, c);
			newick_skip(p);
			if (*p->s == ',') { ++p->s; continue; }
			if (*p->s == ')') { ++p->s; break; }
			p->err = "expected ',' or ')'";
			return -1;
		}
	}
	t->a[v].name = newick_read_label(p);
	newick_skip(p);
	if (*p->s == ':') {
		char *end;
		++p->s;
		t->a[v].length = strtod(p->s, &end);
		if (end == p->s) { p->err = "bad branch length"; return -1; }
		p->s = end;
		p->has_length = 1;
	} else {
		t->a[v].length = -1.0;  // unknown, fixed up later
	}
	return v;
}

// Parse a Newick string. Missing branch lengths are set to 1 (topology only).
// On error returns NULL and sets *err.
static inline tree_t *tree_read_newick(const char *s, const char **err)
{
	newick_parser_t p;
	tree_t *t = (tree_t*)calloc(1, sizeof(tree_t));
	int i;
	p.s = s, p.has_length = 0, p.err = 0;
	t->root = newick_read_node(&p, t);
	if (t->root >= 0) {
		newick_skip(&p);
		if (*p.s != ';') p.err = "expected ';' at the end of the tree";
	}
	if (t->root < 0 || p.err) {
		*err = p.err ? p.err : "parse error";
		tree_destroy(t);
		return 0;
	}
	for (i = 0; i < t->n; ++i)
		if (t->a[i].length < 0) t->a[i].length = (i == t->root || p.has_length) ? 0.0 : 1.0;
	t->a[t->root].length = 0.0;
	tree_set_depth(t);
	*err = 0;
	return t;
}

#endif
