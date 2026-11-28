#ifndef PROB_H
#define PROB_H
#include "data.h"

// Υπολογίζει το β κάθε κόμβου (n τιμές) και το P (nnz τιμές, ίδια διάταξη με το W).
void compute_P(const graph_t *W, double u, double *beta, double *P);

#endif
