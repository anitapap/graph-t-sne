#include "bh.h"
#include <math.h>
#include <stdlib.h>

#define MAX_DEPTH 50   // όριο βάθους: για σημεία στην ίδια θέση

typedef struct Node {
  double x0, y0, size;     // κάτω αριστερή γωνία και πλευρά του κελιού
  int64_t count;           // πόσα σημεία έχει μέσα
  double cx, cy;           // κέντρο μάζας (το γεμίζει το bh_centers)
  int64_t lo, hi;          // τα σημεία του κελιού: t->pts[lo..hi)
  int is_leaf;
  struct Node *child[4];   // NULL αν το τεταρτημόριο είναι άδειο
} Node;

struct Tree {
  int64_t n;
  double *pts;             // τα σημεία, ξαναδιατεταγμένα (x, y, x, y, ...)
  int64_t *ord;            // ord[p] = αρχικός δείκτης του σημείου στη θέση p
  Node *root;
};

static void swap_points(Tree *t, int64_t i, int64_t j) {
  double tx = t->pts[2*i], ty = t->pts[2*i + 1];
  int64_t to = t->ord[i];
  t->pts[2*i] = t->pts[2*j];  t->pts[2*i + 1] = t->pts[2*j + 1];  t->ord[i] = t->ord[j];
  t->pts[2*j] = tx;           t->pts[2*j + 1] = ty;               t->ord[j] = to;
}

// Στο διάστημα [lo, hi) βάζει πρώτα τα σημεία με συντεταγμένη (axis: 0=x, 1=y) < mid.
// Επιστρέφει τη θέση όπου αρχίζουν τα υπόλοιπα.
static int64_t split(Tree *t, int64_t lo, int64_t hi, int axis, double mid) {
  int64_t i = lo, j = hi - 1;
  while (i <= j) {
    if (t->pts[2*i + axis] < mid) i++;
    else swap_points(t, i, j--);
  }
  return i;
}

// Χτίζει το κελί για τα σημεία [lo, hi): μόνο η δομή, χωρίς κέντρα μάζας.
static Node *build(Tree *t, int64_t lo, int64_t hi, double x0, double y0, double size,
                   int depth, int m) {
  Node *node = calloc(1, sizeof *node);
  node->x0 = x0;  node->y0 = y0;  node->size = size;
  node->lo = lo;  node->hi = hi;  node->count = hi - lo;

  if (node->count <= m || depth >= MAX_DEPTH) {   // φύλλο
    node->is_leaf = 1;
    return node;
  }

  // Χωρίζουμε τα σημεία στα 4 τεταρτημόρια. Αρίθμηση: idx = qx + 2*qy.
  double half = size / 2;
  int64_t a = split(t, lo, hi, 1, y0 + half);     // [lo,a): κάτω μισό, [a,hi): πάνω μισό
  int64_t b = split(t, lo, a, 0, x0 + half);      // κάτω: αριστερά [lo,b), δεξιά [b,a)
  int64_t c = split(t, a, hi, 0, x0 + half);      // πάνω: αριστερά [a,c), δεξιά [c,hi)
  int64_t from[4] = { lo, b, a, c };
  int64_t to[4]   = { b,  a, c, hi };

  for (int q = 0; q < 4; q++) {
    if (to[q] == from[q]) continue;
    node->child[q] = build(t, from[q], to[q],
                           x0 + (q & 1) * half, y0 + (q >> 1) * half,
                           half, depth + 1, m);
  }
  return node;
}

// Κέντρα μάζας, από κάτω προς τα πάνω. Σε φύλλο: μέσος όρος των σημείων του.
// Σε εσωτερικό κόμβο: μέσος όρος των κέντρων των παιδιών, με βάρος το πλήθος τους.
static void centers(Tree *t, Node *node) {
  double sx = 0, sy = 0;
  if (node->is_leaf) {
    for (int64_t p = node->lo; p < node->hi; p++) {
      sx += t->pts[2*p];
      sy += t->pts[2*p + 1];
    }
  } else {
    for (int c = 0; c < 4; c++) {
      Node *ch = node->child[c];
      if (!ch) continue;
      centers(t, ch);
      sx += ch->count * ch->cx;
      sy += ch->count * ch->cy;
    }
  }
  node->cx = sx / node->count;
  node->cy = sy / node->count;
}

void bh_centers(Tree *t) { centers(t, t->root); }

// Προσθέτει στο (fx, fy) την (μη κανονικοποιημένη) άπωση και στο Zsum τη συνεισφορά στο Z
// για το σημείο i, που βρίσκεται στο (x, y).
static void walk(const Tree *t, const Node *node, int64_t i, double x, double y,
                 double theta, double *fx, double *fy, double *Zsum) {
  double dx = x - node->cx;
  double dy = y - node->cy;
  double d2 = dx*dx + dy*dy;

  // Κριτήριο της εκφώνησης: διαγώνιος / απόσταση < θ, γραμμένο χωρίς διαίρεση.
  // (Για θ < 1 ένα κελί που περιέχει το i δεν γίνεται ποτέ αποδεκτό.)
  double diagonal = node->size * sqrt(2.0);
  if (diagonal < theta * sqrt(d2)) {
    double w = 1.0 / (1.0 + d2);
    *Zsum += node->count * w;
    *fx   += node->count * w * w * dx;
    *fy   += node->count * w * w * dy;
    return;
  }

  if (node->is_leaf) {                    // τα σημεία ένα-ένα, εκτός από το i
    for (int64_t p = node->lo; p < node->hi; p++) {
      if (t->ord[p] == i) continue;
      double ex = x - t->pts[2*p];
      double ey = y - t->pts[2*p + 1];
      double w  = 1.0 / (1.0 + ex*ex + ey*ey);
      *Zsum += w;
      *fx   += w * w * ex;
      *fy   += w * w * ey;
    }
    return;
  }

  for (int c = 0; c < 4; c++)
    if (node->child[c]) walk(t, node->child[c], i, x, y, theta, fx, fy, Zsum);
}

Tree *bh_build(int64_t n, const double *Y, int leaf_capacity) {
  if (leaf_capacity < 1) leaf_capacity = 1;

  Tree *t = malloc(sizeof *t);
  t->n   = n;
  t->pts = malloc(2 * n * sizeof *t->pts);
  t->ord = malloc(n * sizeof *t->ord);

  double minx = Y[0], maxx = Y[0], miny = Y[1], maxy = Y[1];
  for (int64_t i = 0; i < n; i++) {
    double x = Y[2*i], y = Y[2*i + 1];
    t->pts[2*i] = x;  t->pts[2*i + 1] = y;  t->ord[i] = i;
    if (x < minx) minx = x;
    if (x > maxx) maxx = x;
    if (y < miny) miny = y;
    if (y > maxy) maxy = y;
  }
  double span = fmax(maxx - minx, maxy - miny) * 1.0001 + 1e-12;

  t->root = build(t, 0, n, minx, miny, span, 0, leaf_capacity);
  return t;
}

double bh_repulsion(const Tree *t, const double *Y, double theta, double *Frep) {
  int64_t n = t->n;
  double Z = 0;
  for (int64_t i = 0; i < n; i++) {
    double zi = 0, fx = 0, fy = 0;
    walk(t, t->root, i, Y[2*i], Y[2*i + 1], theta, &fx, &fy, &zi);
    Frep[2*i]     = fx;
    Frep[2*i + 1] = fy;
    Z += zi;
  }
  for (int64_t k = 0; k < 2 * n; k++) Frep[k] /= Z;
  return Z;
}

static void free_node(Node *node) {
  if (!node) return;
  for (int c = 0; c < 4; c++) free_node(node->child[c]);
  free(node);
}

void bh_free(Tree *t) {
  free_node(t->root);
  free(t->pts);
  free(t->ord);
  free(t);
}
