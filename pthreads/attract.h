#ifndef ATTRACT_H
#define ATTRACT_H
#include "data.h"

// Fattr_i = Σ_j P_ij (1 + d_ij²)^-1 (y_i - y_j), πάνω στις ακμές του i.
void attraction(const graph_t *W, const double *P, const double *Y, double *Fattr);

#endif
