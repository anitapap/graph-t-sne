/* attract.c (OpenCilk) -- η έλξη, παράλληλα.
 *
 * Ίδιος υπολογισμός με το serial/attract.c. Η μόνη αλλαγή: for -> cilk_for.
 * Το cilk_for χωρίζει αναδρομικά το διάστημα 0..n σε κομμάτια, και οι workers
 * του Cilk "κλέβουν" (work stealing) κομμάτια από όποιον έχει ακόμα δουλειά.
 * Έτσι οι κόμβοι με χιλιάδες γείτονες ισοκατανέμονται αυτόματα.
 * Κάθε κόμβος γράφει μόνο το δικό του Fattr[2i]: καμία σύγκρουση.
 */
#include "attract.h"
#include <cilk/cilk.h>

void attraction(const graph_t *W, const double *P, const double *Y, double *Fattr) {
  cilk_for (int64_t i = 0; i < W->n; i++) {
    double fx = 0, fy = 0;
    double xi = Y[2*i], yi = Y[2*i + 1];

    for (int64_t k = W->colptr[i]; k < W->colptr[i + 1]; k++) {
      int64_t j = W->row[k];
      double dx = xi - Y[2*j];
      double dy = yi - Y[2*j + 1];
      double w  = 1.0 / (1.0 + dx*dx + dy*dy);

      fx += P[k] * w * dx;
      fy += P[k] * w * dy;
    }

    Fattr[2*i]     = fx;
    Fattr[2*i + 1] = fy;
  }
}
