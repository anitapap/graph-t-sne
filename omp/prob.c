/* prob.c (OpenMP) -- β και P, παράλληλα.
 *
 * Ίδιος αλγόριθμος με το serial/prob.c. Οι αλλαγές:
 *   - ο βρόχος του β μοιράζεται στα νήματα (κάθε κόμβος είναι ανεξάρτητος),
 *     και κάθε νήμα έχει τον ΔΙΚΟ ΤΟΥ προσωρινό πίνακα s,
 *   - ο βρόχος της συμμετρικοποίησης μοιράζεται κι αυτός.
 * Και στους δύο: schedule(dynamic), γιατί οι κόμβοι έχουν πολύ διαφορετικό
 * βαθμό (1 έως 3.299 στο DBLP), άρα πολύ διαφορετική δουλειά.
 */
#include "prob.h"
#include <math.h>
#include <stdlib.h>
 
/* entropy, find_beta, position_of: ΙΔΙΕΣ με το σειριακό. Δεν γράφουν σε τίποτα
 * κοινό (μόνο στα s, p που τους δίνουμε), άρα είναι ασφαλείς από πολλά νήματα. */
 
static double entropy(const double *s, int64_t d, double beta, double *p) {
  double total = 0;
  for (int64_t j = 0; j < d; j++) {
    p[j] = pow(s[j], beta);
    total += p[j];
  }
  double H = 0;
  for (int64_t j = 0; j < d; j++) {
    p[j] /= total;
    if (p[j] > 0) H -= p[j] * log(p[j]);
  }
  return H;
}
  // if (d == 0) return 0.0;   /* isolated node: no neighbours, no attraction */
static double find_beta(const double *w, int64_t d, double u, double *s, double *p) {
  double w_max = w[0];
  for (int64_t j = 1; j < d; j++) if (w[j] > w_max) w_max = w[j];
 
  int all_equal = 1;
  for (int64_t j = 0; j < d; j++) {
    s[j] = w[j] / w_max;
    if (s[j] != 1.0) all_equal = 0;
  }
 
  if (all_equal || u >= (double)d) {
    for (int64_t j = 0; j < d; j++) p[j] = 1.0 / d;
    return 0.0;
  }
 
  double target = log(u);
 
  double low = 0, high = 1;
  int tries = 0;
  while (entropy(s, d, high, p) > target && tries++ < 64) {
    low = high;
    high *= 2;
  }
 
  double beta = high;
  for (int step = 0; step < 200; step++) {
    beta = 0.5 * (low + high);
    double H = entropy(s, d, beta, p);
    if (fabs(H - target) < 1e-5) break;
    if (H > target) low = beta;
    else            high = beta;
  }
  return beta;
}
 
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
 
  /* Μέγιστος βαθμός: κάθε νήμα βρίσκει το μέγιστο στο κομμάτι του,
   * και το reduction(max:...) κρατάει το μεγαλύτερο από όλα. */
  int64_t max_degree = 0;
  #pragma omp parallel for reduction(max:max_degree)
  for (int64_t i = 0; i < n; i++) {
    int64_t d = W->colptr[i + 1] - W->colptr[i];
    if (d > max_degree) max_degree = d;
  }
 
  double *cond = malloc(W->nnz * sizeof *cond);   /* p_{j|i}, κοινό: κάθε κόμβος
                                                     γράφει μόνο στις δικές του θέσεις */
 
  /* Βρόχος 1: β για κάθε κόμβο. */
  #pragma omp parallel
  {
    /* Μέσα στο parallel: κάθε νήμα εκτελεί αυτό το malloc, άρα κάθε νήμα
     * έχει ΔΙΚΟ ΤΟΥ s. Αν το s ήταν κοινό, δύο νήματα θα έγραφαν πάνω του
     * ταυτόχρονα και τα αποτελέσματα θα χαλούσαν (data race). */
    double *s = malloc(max_degree * sizeof *s);
 
    #pragma omp for schedule(dynamic, 64)
    for (int64_t i = 0; i < n; i++) {
      int64_t start = W->colptr[i];
      int64_t d     = W->colptr[i + 1] - start;
      beta[i] = find_beta(W->val + start, d, u, s, cond + start);
    }
    free(s);
  }   /* <- εδώ όλα τα νήματα περιμένουν (barrier): ο βρόχος 2 χρειάζεται
           ΟΛΑ τα cond, και του γείτονα, όχι μόνο του δικού του κόμβου */
 
  /* Βρόχος 2: συμμετρικοποίηση. Κάθε i γράφει μόνο στα δικά του P[k]. */
  #pragma omp parallel for schedule(dynamic, 64)
  for (int64_t i = 0; i < n; i++)
    for (int64_t k = W->colptr[i]; k < W->colptr[i + 1]; k++) {
      int64_t j = W->row[k];
      P[k] = (cond[k] + cond[position_of(W, j, i)]) / (2.0 * n);
    }
 
  free(cond);
}
 
