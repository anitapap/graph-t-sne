#include "prob.h"
#include <math.h>
#include <stdlib.h>

#define TOLERANCE 1e-5
#define MAX_STEPS 200

// Για ένα β: γράφει τις πιθανότητες στο probs και επιστρέφει την εντροπία.
static double entropy_for_beta(const double *log_w, int64_t count, double beta, double *probs) {
  double total = 0;
  double weighted_log = 0;

  for (int64_t j = 0; j < count; j++) {
    probs[j] = exp(beta * log_w[j]);
    total += probs[j];
    weighted_log += probs[j] * log_w[j];
  }

  for (int64_t j = 0; j < count; j++) probs[j] /= total;

  return log(total) - beta * weighted_log / total;
}

// Για έναν κόμβο: βρίσκει το β ώστε η εντροπία να είναι log(u).
static double find_beta(const double *w, int64_t count, double u, double *log_w, double *probs) {
  double w_max = w[0];
  for (int64_t j = 1; j < count; j++)
    if (w[j] > w_max) w_max = w[j];

  int all_equal = 1;
  for (int64_t j = 0; j < count; j++) {
    log_w[j] = log(w[j] / w_max);
    if (w[j] != w_max) all_equal = 0;
  }

  if (all_equal || u >= (double)count) {
    for (int64_t j = 0; j < count; j++) probs[j] = 1.0 / count;
    return 0.0;
  }

  double target = log(u);

  // Βήμα 1: βρες διάστημα [low, high] που περιέχει τη λύση
  double low = 0, high = 1;
  double H = entropy_for_beta(log_w, count, high, probs);
  int tries = 0;
  while (H > target && tries++ < 64) {
    low = high;
    high *= 2;
    H = entropy_for_beta(log_w, count, high, probs);
  }

  // Βήμα 2: διχοτόμηση
  double beta = high;
  for (int step = 0; step < MAX_STEPS && fabs(H - target) >= TOLERANCE; step++) {
    beta = 0.5 * (low + high);
    H = entropy_for_beta(log_w, count, beta, probs);
    if (H > target) low = beta;
    else            high = beta;
  }
  return beta;
}

// Θέση του row_index μέσα στη λίστα της στήλης col. Επιστρέφει -1 αν δεν βρεθεί.
static int64_t position_of(const graph_t *W, int64_t col, int64_t row_index) {
  int64_t left = W->colptr[col];
  int64_t right = W->colptr[col + 1] - 1;

  while (left <= right) {
    int64_t mid = (left + right) / 2;
    if (W->row[mid] == row_index) return mid;
    if (W->row[mid] < row_index) left = mid + 1;
    else                         right = mid - 1;
  }
  return -1;
}

void compute_P(const graph_t *W, double u, double *beta, double *P) {
  int64_t n = W->n;

  int64_t max_degree = 0;
  for (int64_t i = 0; i < n; i++) {
    int64_t deg = W->colptr[i + 1] - W->colptr[i];
    if (deg > max_degree) max_degree = deg;
  }

  double *cond  = malloc(W->nnz * sizeof *cond);     // p_{j|i}, ένα για κάθε ακμή
  double *log_w = malloc(max_degree * sizeof *log_w); // προσωρινός χώρος για έναν κόμβο

  for (int64_t i = 0; i < n; i++) {
    int64_t start = W->colptr[i];
    int64_t deg   = W->colptr[i + 1] - start;
    beta[i] = find_beta(W->val + start, deg, u, log_w, cond + start);
  }

  for (int64_t i = 0; i < n; i++)
    for (int64_t k = W->colptr[i]; k < W->colptr[i + 1]; k++) {
      int64_t j = W->row[k];
      P[k] = (cond[k] + cond[position_of(W, j, i)]) / (2.0 * n);
    }

  free(log_w);
  free(cond);
}