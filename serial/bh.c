#include "bh.h"
#include <math.h>
#include <stdlib.h>

#define MAX_DEPTH 50   // όριο βάθους: για σημεία στην ίδια θέση

struct Node {
  double x0, y0, size;     // κάτω αριστερή γωνία και πλευρά του κελιού
  int64_t count;           // πόσα σημεία έχει μέσα
  double sx, sy;           // αθροίσματα x, y (κέντρο μάζας = sx/count, sy/count)
  int is_leaf;             // 1 αν δεν έχει παιδιά
  double px, py;           // το σημείο του φύλλου
  struct Node *child[4];
};

static Node *make_node(double x0, double y0, double size) {
  Node *n = calloc(1, sizeof *n);
  n->x0 = x0;
  n->y0 = y0;
  n->size = size;
  return n;
}

static void insert(Node *node, double x, double y, int depth);

// Στέλνει ένα σημείο στο κατάλληλο παιδί
static void push_down(Node *node, double x, double y, int depth) {
  double half = node->size / 2;
  int qx = x >= node->x0 + half;
  int qy = y >= node->y0 + half;
  int idx = qx + 2 * qy;

  if (!node->child[idx])
    node->child[idx] = make_node(node->x0 + qx * half, node->y0 + qy * half, half);

  insert(node->child[idx], x, y, depth + 1);
}

static void insert(Node *node, double x, double y, int depth) {
  node->count++;
  node->sx += x;
  node->sy += y;

  if (node->count == 1) {            // άδειο κελί: γίνεται φύλλο
    node->is_leaf = 1;
    node->px = x;
    node->py = y;
    return;
  }

  if (node->is_leaf) {               // φύλλο με ένα σημείο: το χωρίζουμε
    if (depth >= MAX_DEPTH) return;  // δεν χωρίζεται άλλο: τα σημεία μένουν μαζί
    node->is_leaf = 0;
    push_down(node, node->px, node->py, depth);
  }

  push_down(node, x, y, depth);
}

// Προσθέτει στο (fx, fy) την άπωση και στο Zsum τη συνεισφορά στο Z, για το σημείο (x, y).
static void walk(const Node *node, double x, double y, double theta,
                 double *fx, double *fy, double *Zsum) {
  if (!node || node->count == 0) return;

  double dx = x - node->sx / node->count;
  double dy = y - node->sy / node->count;
  double d2 = dx*dx + dy*dy;

  if (d2 == 0) return;   // το ίδιο το σημείο

  // Κριτήριο της εκφώνησης: διαγώνιος κελιού / απόσταση < θ
  double diagonal = node->size * sqrt(2.0);
  if (node->is_leaf || diagonal / sqrt(d2) < theta) {
    double w = 1.0 / (1.0 + d2);
    *Zsum += node->count * w;
    *fx   += node->count * w * w * dx;
    *fy   += node->count * w * w * dy;
    return;
  }

  for (int c = 0; c < 4; c++)
    walk(node->child[c], x, y, theta, fx, fy, Zsum);
}

Node *bh_build(int64_t n, const double *Y) {
  double minx = Y[0], maxx = Y[0], miny = Y[1], maxy = Y[1];
  for (int64_t i = 1; i < n; i++) {
    if (Y[2*i]     < minx) minx = Y[2*i];
    if (Y[2*i]     > maxx) maxx = Y[2*i];
    if (Y[2*i + 1] < miny) miny = Y[2*i + 1];
    if (Y[2*i + 1] > maxy) maxy = Y[2*i + 1];
  }
  double span = fmax(maxx - minx, maxy - miny) * 1.0001 + 1e-12;

  Node *root = make_node(minx, miny, span);
  for (int64_t i = 0; i < n; i++)
    insert(root, Y[2*i], Y[2*i + 1], 0);
  return root;
}

double bh_repulsion(const Node *root, int64_t n, const double *Y, double theta, double *Frep) {
  double Z = 0;
  for (int64_t i = 0; i < n; i++) {
    double zi = 0, fx = 0, fy = 0;
    walk(root, Y[2*i], Y[2*i + 1], theta, &fx, &fy, &zi);
    Frep[2*i]     = fx;
    Frep[2*i + 1] = fy;
    Z += zi;
  }
  for (int64_t k = 0; k < 2 * n; k++) Frep[k] /= Z;
  return Z;
}

void bh_free(Node *node) {
  if (!node) return;
  for (int c = 0; c < 4; c++) bh_free(node->child[c]);
  free(node);
}