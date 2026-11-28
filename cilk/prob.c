/* prob.c (OpenCilk) -- β και P, παράλληλα.
 *
 * Ίδιος αλγόριθμος με το serial/prob.c. Οι αλλαγές:
 *   - οι βρόχοι πάνω στους κόμβους έγιναν cilk_for,
 *   - ο βρόχος του β τρέχει σε ΚΟΜΜΑΤΙΑ των CHUNK κόμβων, και κάθε κομμάτι
 *     φτιάχνει τον δικό του προσωρινό πίνακα s. Στο Cilk δεν ξέρουμε (και δεν
 *     μας ενδιαφέρει) ποιος worker τρέχει τι, οπότε ο "ιδιωτικός χώρος" δένεται
 *     με το κομμάτι της δουλειάς, όχι με το νήμα.
 */
#include "prob.h"
#include <math.h>
#include <stdlib.h>
#include <cilk/cilk.h>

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

#define CHUNK 64   /* κόμβοι ανά κομμάτι στον βρόχο του β */

void compute_P(const graph_t *W, double u, double *beta, double *P) {
  int64_t n = W->n;

  /* Μέγιστος βαθμός: ένα πέρασμα O(n), πολύ φθηνό (< 1 ms), μένει σειριακό. */
  int64_t max_degree = 0;
  for (int64_t i = 0; i < n; i++) {
    int64_t d = W->colptr[i + 1] - W->colptr[i];
    if (d > max_degree) max_degree = d;
  }

  double *cond = malloc(W->nnz * sizeof *cond);

  /* Βρόχος 1: β, σε κομμάτια των CHUNK κόμβων. Κάθε κομμάτι έχει δικό του s,
   * άρα δύο workers δεν γράφουν ποτέ στον ίδιο προσωρινό πίνακα. */
  int64_t nchunks = (n + CHUNK - 1) / CHUNK;
  cilk_for (int64_t c = 0; c < nchunks; c++) {
    double *s = malloc(max_degree * sizeof *s);
    int64_t lo = c * CHUNK, hi = lo + CHUNK < n ? lo + CHUNK : n;
    for (int64_t i = lo; i < hi; i++) {
      int64_t start = W->colptr[i];
      int64_t d     = W->colptr[i + 1] - start;
      beta[i] = find_beta(W->val + start, d, u, s, cond + start);
    }
    free(s);
  }
  /* <- ένα cilk_for τελειώνει μόνο όταν τελειώσουν ΟΛΕΣ οι επαναλήψεις του,
   *    άρα εδώ όλα τα cond είναι έτοιμα για τη συμμετρικοποίηση. */

  /* Βρόχος 2: συμμετρικοποίηση. Κάθε i γράφει μόνο τα δικά του P[k]. */
  cilk_for (int64_t i = 0; i < n; i++)
    for (int64_t k = W->colptr[i]; k < W->colptr[i + 1]; k++) {
      int64_t j = W->row[k];
      P[k] = (cond[k] + cond[position_of(W, j, i)]) / (2.0 * n);
    }

  free(cond);
}
