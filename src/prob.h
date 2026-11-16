/* prob.h -- Βήμα 1: υπολογισμός του πίνακα πιθανοτήτων P από τον γράφο W. */
#ifndef PROB_H
#define PROB_H
#include "data.h"

/* Υπολογίζει:
 *   beta[i] : το β του κόμβου i (μέγεθος n)
 *   P[k]    : το p_ij για την ακμή k, στην ΙΔΙΑ θέση με το W.val[k] (μέγεθος nnz)
 * Ο P έχει ακριβώς το ίδιο "σχέδιο" (colptr, row) με τον W. */
void compute_P(const graph_t *W, double u, double *beta, double *P);

#endif
