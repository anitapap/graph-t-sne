#include "attract.h"

void attraction(const graph_t *W, const double *P, const double *Y, double *Fattr) {
  for (int64_t i = 0; i < W->n; i++) {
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