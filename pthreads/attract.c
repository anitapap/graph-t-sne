/* attract.c (Pthreads) -- η έλξη, παράλληλα.
 *
 * Ίδιος υπολογισμός με το serial/attract.c. Ο βρόχος πάνω στους κόμβους
 * μπήκε σε μια συνάρτηση "σώμα" (attr_body) που υπολογίζει τους κόμβους
 * [lo, hi). Το par_for τη μοιράζει στα νήματα σε κομμάτια των 64.
 * Κάθε κόμβος γράφει μόνο το δικό του Fattr[2i], οπότε δεν χρειάζεται κλείδωμα.
 */
#include "attract.h"
#include "par.h"

typedef struct { const graph_t *W; const double *P, *Y; double *Fattr; } attr_arg;

static void attr_body(int64_t lo, int64_t hi, int tid, void *p) {
  (void)tid;                                  /* δεν χρειάζεται εδώ */
  attr_arg *a = p;
  const graph_t *W = a->W;
  for (int64_t i = lo; i < hi; i++) {
    double fx = 0, fy = 0;
    double xi = a->Y[2*i], yi = a->Y[2*i + 1];

    for (int64_t k = W->colptr[i]; k < W->colptr[i + 1]; k++) {
      int64_t j = W->row[k];
      double dx = xi - a->Y[2*j];
      double dy = yi - a->Y[2*j + 1];
      double w  = 1.0 / (1.0 + dx*dx + dy*dy);

      fx += a->P[k] * w * dx;
      fy += a->P[k] * w * dy;
    }

    a->Fattr[2*i]     = fx;
    a->Fattr[2*i + 1] = fy;
  }
}

void attraction(const graph_t *W, const double *P, const double *Y, double *Fattr) {
  attr_arg a = { W, P, Y, Fattr };
  par_for(W->n, 64, attr_body, &a);
}
