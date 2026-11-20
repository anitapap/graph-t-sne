#include "bh.h"
#include <math.h>
#include <stdlib.h>
#include <pthread.h>
//#include <omp.h>
#define MAX_DEPTH 50   // όριο βάθους: για σημεία στην ίδια θέση

typedef struct Node {
  double x0, y0, size;     // γωνία και μέγεθος του κελιού
  int64_t count;           // πόσα σημεία μέσα
  double sx, sy;           // αθροίσματα x και y, για το κέντρο μάζας
  int is_leaf;             // 1 αν δεν έχει παιδιά
  double px, py;           // θέση του σημείου, όταν είναι φύλλο
  struct Node *child[4];
} Node;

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

  if (node->count == 1) {          // κενό κελί
    node->is_leaf = 1;
    node->px = x;
    node->py = y;
    return;
  }

  if (node->is_leaf) {
    if (depth >= MAX_DEPTH) return;   // δεν μπορούμε να χωρίσουμε άλλο: μένουν μαζί
    node->is_leaf = 0;
    push_down(node, node->px, node->py, depth);
  }

  push_down(node, x, y, depth);
}

// Αθροίζει το Z και την άπωση (χωρίς διαίρεση με Z) για το σημείο (x, y)
static void bh_force(const Node *node, double x, double y, double theta,
                     double *fx, double *fy, double *Zsum) {
  if (!node || node->count == 0) return;

  double dx = x - node->sx / node->count;
  double dy = y - node->sy / node->count;
  double d2 = dx*dx + dy*dy;

  if (d2 == 0) return;   // ο ίδιος κόμβος

  if (node->is_leaf || node->size / sqrt(d2) < theta) {
    double w = 1.0 / (1.0 + d2);
    *Zsum += node->count * w;
    *fx   += node->count * w * w * dx;
    *fy   += node->count * w * w * dy;
    return;
  }

  for (int c = 0; c < 4; c++)
    bh_force(node->child[c], x, y, theta, fx, fy, Zsum);
}

static void free_tree(Node *node) {
  if (!node) return;
  for (int c = 0; c < 4; c++) free_tree(node->child[c]);
  free(node);
}

double barnes_hut_repulsion(int64_t n, const double *Y, double theta, double *Frep) {
  // Βρίσκουμε το ορθογώνιο που περιέχει όλα τα σημεία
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

  double Z = 0;
  for (int64_t i = 0; i < n; i++) {
    double zi = 0, fx = 0, fy = 0;
    bh_force(root, Y[2*i], Y[2*i + 1], theta, &fx, &fy, &zi);
    Frep[2*i]     = fx;
    Frep[2*i + 1] = fy;
    Z += zi;
  }

  for (int64_t k = 0; k < 2 * n; k++)
    Frep[k] /= Z;

  free_tree(root);
  return Z;
}
typedef struct {
  const Node *root;
  const double *Y;
  double theta;
  double *Frep;
  int64_t from, to;   // το διάστημα κόμβων αυτού του νήματος: [from, to)
  double Zpart;       // το μερικό Z του νήματος
} task_t;

static void *bh_worker(void *arg) {
  task_t *t = arg;
  t->Zpart = 0;
  for (int64_t i = t->from; i < t->to; i++) {
    double zi = 0, fx = 0, fy = 0;
    bh_force(t->root, t->Y[2*i], t->Y[2*i + 1], t->theta, &fx, &fy, &zi);
    t->Frep[2*i]     = fx;
    t->Frep[2*i + 1] = fy;
    t->Zpart += zi;
  }
  return NULL;
}

double barnes_hut_repulsion_pthreads(int64_t n, const double *Y, double theta,
                                     double *Frep, int nthreads) {
  // Βρίσκουμε το ορθογώνιο (όπως στη σειριακή έκδοση)
  double minx = Y[0], maxx = Y[0], miny = Y[1], maxy = Y[1];
  for (int64_t i = 1; i < n; i++) {
    if (Y[2*i]     < minx) minx = Y[2*i];
    if (Y[2*i]     > maxx) maxx = Y[2*i];
    if (Y[2*i + 1] < miny) miny = Y[2*i + 1];
    if (Y[2*i + 1] > maxy) maxy = Y[2*i + 1];
  }
  double span = fmax(maxx - minx, maxy - miny) * 1.0001 + 1e-12;

  // Χτίζουμε το δέντρο: σειριακά, μία φορά
  Node *root = make_node(minx, miny, span);
  for (int64_t i = 0; i < n; i++)
    insert(root, Y[2*i], Y[2*i + 1], 0);

  // Μοιράζουμε τους κόμβους στα νήματα
  pthread_t *th = malloc(nthreads * sizeof *th);
  task_t    *tk = malloc(nthreads * sizeof *tk);
  int64_t chunk = (n + nthreads - 1) / nthreads;

  for (int t = 0; t < nthreads; t++) {
    int64_t from = t * chunk < n ? t * chunk : n;
    int64_t to   = (t + 1) * chunk < n ? (t + 1) * chunk : n;
    tk[t] = (task_t){ root, Y, theta, Frep, from, to, 0.0 };
    pthread_create(&th[t], NULL, bh_worker, &tk[t]);
  }

  // Περιμένουμε τα νήματα και αθροίζουμε τα μερικά Z
  double Z = 0;
  for (int t = 0; t < nthreads; t++) {
    pthread_join(th[t], NULL);
    Z += tk[t].Zpart;
  }

  for (int64_t k = 0; k < 2 * n; k++)
    Frep[k] /= Z;

  free(th);
  free(tk);
  free_tree(root);
  return Z;
}
void bh_build_only(int64_t n, const double *Y) {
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
  free_tree(root);
}
// Παράλληλη έκδοση με OpenMP: το δέντρο χτίζεται σειριακά, οι δυνάμεις μοιράζονται
double barnes_hut_repulsion_omp(int64_t n, const double *Y, double theta, double *Frep) {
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

  double Z = 0;
  #pragma omp parallel for reduction(+:Z) schedule(static)
  for (int64_t i = 0; i < n; i++) {
    double zi = 0, fx = 0, fy = 0;
    bh_force(root, Y[2*i], Y[2*i + 1], theta, &fx, &fy, &zi);
    Frep[2*i]     = fx;
    Frep[2*i + 1] = fy;
    Z += zi;
  }

  for (int64_t k = 0; k < 2 * n; k++)
    Frep[k] /= Z;

  free_tree(root);
  return Z;
}


#ifdef CILK_ENABLED
#include <cilk/cilk.h>

// Παράλληλη έκδοση με OpenCilk: cilk_for στις δυνάμεις, Z αθροίζεται μετά
double barnes_hut_repulsion_cilk(int64_t n, const double *Y, double theta, double *Frep) {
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

  double *zi_arr = malloc(n * sizeof *zi_arr);
  cilk_for (int64_t i = 0; i < n; i++) {
    double zi = 0, fx = 0, fy = 0;
    bh_force(root, Y[2*i], Y[2*i + 1], theta, &fx, &fy, &zi);
    Frep[2*i]     = fx;
    Frep[2*i + 1] = fy;
    zi_arr[i] = zi;
  }

  double Z = 0;
  for (int64_t i = 0; i < n; i++)
    Z += zi_arr[i];

  for (int64_t k = 0; k < 2 * n; k++)
    Frep[k] /= Z;

  free(zi_arr);
  free_tree(root);
  return Z;
}
#endif