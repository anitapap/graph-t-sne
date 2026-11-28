/* prob.c (Pthreads) -- β και P, παράλληλα.
 *
 * Ίδιος αλγόριθμος με το serial/prob.c. Κάθε βρόχος του compute_P έγινε μια
 * συνάρτηση "σώμα" που δουλεύει σε κομμάτι [lo, hi) των κόμβων, και το par_for
 * τη μοιράζει στα νήματα δυναμικά (κόμβοι με πολύ διαφορετικό βαθμό).
 * Κάθε νήμα έχει τον δικό του προσωρινό πίνακα s (s[tid]).
 */
#include "prob.h"
#include <math.h>
#include <stdlib.h>
#include "par.h"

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

/* --- Τα "σώματα" των βρόχων --------------------------------------------- */

typedef struct {
  const graph_t *W;
  double u;
  double *beta, *cond, *P;
  double **s;            /* s[tid]: ο προσωρινός πίνακας του κάθε νήματος */
  int64_t *maxdeg;       /* maxdeg[tid]: το μέγιστο βαθμό που είδε κάθε νήμα */
} prob_arg;

/* Μέγιστος βαθμός: κάθε νήμα γράφει μόνο στο δικό του maxdeg[tid]. */
static void maxdeg_body(int64_t lo, int64_t hi, int tid, void *p) {
  prob_arg *a = p;
  int64_t m = a->maxdeg[tid];
  for (int64_t i = lo; i < hi; i++) {
    int64_t d = a->W->colptr[i + 1] - a->W->colptr[i];
    if (d > m) m = d;
  }
  a->maxdeg[tid] = m;
}

/* Βρόχος 1: β για κάθε κόμβο, με τον s του νήματος. */
static void beta_body(int64_t lo, int64_t hi, int tid, void *p) {
  prob_arg *a = p;
  for (int64_t i = lo; i < hi; i++) {
    int64_t start = a->W->colptr[i];
    int64_t d     = a->W->colptr[i + 1] - start;
    a->beta[i] = find_beta(a->W->val + start, d, a->u, a->s[tid], a->cond + start);
  }
}

/* Βρόχος 2: συμμετρικοποίηση. */
static void sym_body(int64_t lo, int64_t hi, int tid, void *p) {
  (void)tid;
  prob_arg *a = p;
  const graph_t *W = a->W;
  double two_n = 2.0 * W->n;
  for (int64_t i = lo; i < hi; i++)
    for (int64_t k = W->colptr[i]; k < W->colptr[i + 1]; k++) {
      int64_t j = W->row[k];
      a->P[k] = (a->cond[k] + a->cond[position_of(W, j, i)]) / two_n;
    }
}

void compute_P(const graph_t *W, double u, double *beta, double *P) {
  int64_t n = W->n;
  int p = par_threads();

  prob_arg a = { W, u, beta, NULL, P, NULL, NULL };
  a.maxdeg = calloc(p, sizeof *a.maxdeg);
  par_for(n, 4096, maxdeg_body, &a);
  int64_t max_degree = 0;
  for (int t = 0; t < p; t++) if (a.maxdeg[t] > max_degree) max_degree = a.maxdeg[t];

  a.cond = malloc(W->nnz * sizeof *a.cond);
  a.s = malloc(p * sizeof *a.s);
  for (int t = 0; t < p; t++) a.s[t] = malloc(max_degree * sizeof **a.s);

  par_for(n, 64, beta_body, &a);   /* το par_for επιστρέφει όταν τελειώσουν ΟΛΑ */
  par_for(n, 64, sym_body, &a);    /* τα νήματα, άρα εδώ όλα τα cond είναι έτοιμα */

  for (int t = 0; t < p; t++) free(a.s[t]);
  free(a.s);
  free(a.maxdeg);
  free(a.cond);
}
