#include "attract.h"

// Για κάθε κόμβο i: Fattr(i) = Σ_j  P_ij * w_ij * (y_i - y_j),  w_ij = 1/(1 + |y_i - y_j|²)
void attraction(const graph_t *W, const double *P, const double *Y, double *Fattr) {
  for (int64_t i = 0; i < W->n; i++) {
    double fx = 0, fy = 0;                      // το άθροισμα για τον κόμβο i
    double xi = Y[2*i], yi = Y[2*i + 1];        // θέση του i

    // Οι γείτονες του i είναι οι ακμές k = colptr[i] ... colptr[i+1]-1
    for (int64_t k = W->colptr[i]; k < W->colptr[i + 1]; k++) {
      int64_t j = W->row[k];                    // ο γείτονας
      double dx = xi - Y[2*j];                  // διαφορά θέσεων στον άξονα x
      double dy = yi - Y[2*j + 1];              // διαφορά θέσεων στον άξονα y
      double w  = 1.0 / (1.0 + dx*dx + dy*dy); // μικραίνει όταν ο γείτονας είναι μακριά

      fx += P[k] * w * dx;                      // P[k] είναι η πιθανότητα της ακμής k
      fy += P[k] * w * dy;
    }

    Fattr[2*i]     = fx;
    Fattr[2*i + 1] = fy;
  }
}