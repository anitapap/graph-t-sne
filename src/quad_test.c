#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

typedef struct Node {
  double x0, y0, size;        // κάτω-αριστερά γωνία και μέγεθος του κελιού
  int64_t count;              // πόσοι κόμβοι υπάρχουν μέσα
  double sx, sy;              // άθροισμα των x και των y (για το κέντρο μάζας)
  int has_point;              // 1 αν είναι φύλλο με έναν κόμβο
  double px, py;              // θέση αυτού του κόμβου
  struct Node *child[4];      // παιδιά, NULL αν δεν υπάρχουν
} Node;

static Node *make_node(double x0, double y0, double size) {
  Node *n = calloc(1, sizeof *n);
  n->x0 = x0;
  n->y0 = y0;
  n->size = size;
  return n;
}
static void insert(Node *node, double x, double y);
// Στέλνει ένα σημείο στο κατάλληλο παιδί, και το δημιουργεί αν δεν υπάρχει
static void push_down(Node *node, double x, double y) {
  double half = node->size / 2;
  int qx = x >= node->x0 + half;   // 1 = δεξιά, 0 = αριστερά
  int qy = y >= node->y0 + half;   // 1 = πάνω, 0 = κάτω
  int idx = qx + 2 * qy;

  if (!node->child[idx])
    node->child[idx] = make_node(node->x0 + qx * half, node->y0 + qy * half, half);

  insert(node->child[idx], x, y);
}

// Προσθέτει ένα σημείο στο κελί
static void insert(Node *node, double x, double y) {
  node->count++;
  node->sx += x;
  node->sy += y;

  if (node->count == 1) {              // κενό κελί: αποθηκεύουμε το σημείο
    node->has_point = 1;
    node->px = x;
    node->py = y;
    return;
  }

  if (node->has_point) {               // ήταν φύλλο: σπρώχνουμε το παλιό σημείο κάτω
    node->has_point = 0;
    push_down(node, node->px, node->py);
  }

  push_down(node, x, y);
}
// Αθροίζει το Z και την άπωση (χωρίς διαίρεση με Z) για το σημείο (x, y)
static void bh_force(const Node *node, double x, double y, double theta,
                     double *fx, double *fy, double *Zsum) {
  if (!node || node->count == 0) return;

  double cx = node->sx / node->count;
  double cy = node->sy / node->count;
  double dx = x - cx;
  double dy = y - cy;
  double d2 = dx*dx + dy*dy;

  if (d2 == 0) return;   // ο ίδιος κόμβος: δεν συνεισφέρει

  if (node->has_point || node->size / sqrt(d2) < theta) {
    double w = 1.0 / (1.0 + d2);
    *Zsum += node->count * w;
    *fx   += node->count * w * w * dx;
    *fy   += node->count * w * w * dy;
    return;
  }

  for (int c = 0; c < 4; c++)
    bh_force(node->child[c], x, y, theta, fx, fy, Zsum);
}
int main(void) {
  Node *root = make_node(0, 0, 2);

  double pts[5][2] = {
    {0.5, 0.5},   // A
    {1.5, 0.5},   // B
    {0.5, 1.5},   // C
    {1.5, 1.5},   // D
    {0.6, 0.4}    // E
  };

  for (int i = 0; i < 5; i++)
    insert(root, pts[i][0], pts[i][1]);

  printf("root: count = %lld, center = (%.2f, %.2f)\n",
         (long long)root->count, root->sx / root->count, root->sy / root->count);

  printf("κάτω-αριστερά: count = %lld\n", (long long)root->child[0]->count);
    double fx = 0, fy = 0, Z = 0;
  bh_force(root, pts[0][0], pts[0][1], 0.0, &fx, &fy, &Z);
  printf("θ=0   : Z_A = %.6f, Frep_A = (%.6f, %.6f)\n", Z, fx / Z, fy / Z);

  fx = fy = Z = 0;
  bh_force(root, pts[0][0], pts[0][1], 0.5, &fx, &fy, &Z);
  printf("θ=0.5 : Z_A = %.6f, Frep_A = (%.6f, %.6f)\n", Z, fx / Z, fy / Z);
  return 0;
}