#include "prob.h"
#include <math.h>
#include <stdlib.h>

// Δίνεται β και οι σχετικές ισχύς s[j] (μεταξύ 0 και 1).
// Γράφει στο p τις πιθανότητες p_j ∝ s_j^β και επιστρέφει την εντροπία τους.
static double entropy(const double *s, int64_t d, double beta, double *p) {
  double total = 0;
  for (int64_t j = 0; j < d; j++) {
    p[j] = pow(s[j], beta);
    total += p[j];
  }
  double H = 0;
  for (int64_t j = 0; j < d; j++) {
    p[j] /= total;                          // κανονικοποίηση: άθροισμα = 1
    if (p[j] > 0) H -= p[j] * log(p[j]);    // H = -Σ p log p
  }
  return H;
}

// Βρίσκει το β ενός κόμβου. w = τα βάρη των d γειτόνων του.
// s, p = προσωρινοί πίνακες μεγέθους d. Στο τέλος το p έχει τις πιθανότητες.
static double find_beta(const double *w, int64_t d, double u, double *s, double *p) {
  // Κλιμάκωση: s = w / w_max, ώστε ο μεγαλύτερος να έχει s = 1.
  double w_max = w[0];
  for (int64_t j = 1; j < d; j++) if (w[j] > w_max) w_max = w[j];

  int all_equal = 1;
  for (int64_t j = 0; j < d; j++) {
    s[j] = w[j] / w_max;
    if (s[j] != 1.0) all_equal = 0;
  }

  // Ειδική περίπτωση: όλα ίσα, ή λιγότεροι από u γείτονες.
  // Τότε ο στόχος είναι ο μέγιστος δυνατός (ομοιόμορφη κατανομή), δηλαδή β = 0.
  if (all_equal || u >= (double)d) {
    for (int64_t j = 0; j < d; j++) p[j] = 1.0 / d;
    return 0.0;
  }

  double target = log(u);

  // Βήμα 1: βρες διάστημα [low, high] που περιέχει τη λύση
  double low = 0, high = 1;
  while (entropy(s, d, high, p) > target) {
    low = high;
    high *= 2;
  }

  // Βήμα 2: διχοτόμηση
  double beta = high;
  for (int step = 0; step < 200; step++) {
    beta = 0.5 * (low + high);
    double H = entropy(s, d, beta, p);
    if (fabs(H - target) < 1e-5) break;     // αρκετά κοντά
    if (H > target) low = beta;             // εντροπία πολύ μεγάλη: χρειάζεται μεγαλύτερο β
    else            high = beta;
  }
  return beta;
}

// Θέση της ακμής (col, row_index) μέσα στα row[] και val[]. Η στήλη col έχει
// τις γραμμές της ταξινομημένες, οπότε κάνουμε δυαδική αναζήτηση.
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

  // Μέγιστος βαθμός, για το μέγεθος του προσωρινού πίνακα
  int64_t max_degree = 0;
  for (int64_t i = 0; i < n; i++) {
    int64_t d = W->colptr[i + 1] - W->colptr[i];
    if (d > max_degree) max_degree = d;
  }

  double *cond = malloc(W->nnz * sizeof *cond);   // p_{j|i} για κάθε ακμή
  double *s    = malloc(max_degree * sizeof *s);  // προσωρινός πίνακας

  // Βήμα 1: για κάθε κόμβο i βρίσκουμε το β_i και τις πιθανότητες p_{j|i}
  for (int64_t i = 0; i < n; i++) {
    int64_t start = W->colptr[i];
    int64_t d     = W->colptr[i + 1] - start;
    beta[i] = find_beta(W->val + start, d, u, s, cond + start);
  }

  // Βήμα 2: συμμετρικοποίηση p_ij = (p_{j|i} + p_{i|j}) / (2n)
  for (int64_t i = 0; i < n; i++)
    for (int64_t k = W->colptr[i]; k < W->colptr[i + 1]; k++) {
      int64_t j = W->row[k];
      P[k] = (cond[k] + cond[position_of(W, j, i)]) / (2.0 * n);
    }

  free(s);
  free(cond);
}