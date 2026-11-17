#include "repel.h"

// Επιστρέφει το Z και γεμίζει το Frep (2n τιμές)
double repulsion_naive(int64_t n, const double *Y, double *Frep) {
  double Z = 0;

  // Πρώτο πέρασμα: Z = άθροισμα όλων των w για ζεύγη i != j
  for (int64_t i = 0; i < n; i++)
    for (int64_t j = 0; j < n; j++) {
      if (i == j) continue;
      double dx = Y[2*i] - Y[2*j];
      double dy = Y[2*i + 1] - Y[2*j + 1];
      Z += 1.0 / (1.0 + dx*dx + dy*dy);
    }

  // Δεύτερο πέρασμα: Frep_i = Σ_j (w² / Z) · (y_i − y_j)
  for (int64_t i = 0; i < n; i++) {
    double fx = 0, fy = 0;
    for (int64_t j = 0; j < n; j++) {
      if (i == j) continue;
      double dx = Y[2*i] - Y[2*j];
      double dy = Y[2*i + 1] - Y[2*j + 1];
      double w  = 1.0 / (1.0 + dx*dx + dy*dy);
      fx += w * w * dx;
      fy += w * w * dy;
    }
    Frep[2*i]     = fx / Z;
    Frep[2*i + 1] = fy / Z;
  }
  return Z;
}