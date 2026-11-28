/* direct.c (OpenMP) -- άμεσο O(n^2) άθροισμα της άπωσης απέναντι στο Barnes-Hut.
 *
 * Η εκφώνηση: "For k49_norm_10NN, also compute the repulsion directly, O(n^2),
 * in parallel. Is your Barnes-Hut faster? By how much? Below what n is the
 * direct sum faster?"
 *
 * Για κάθε n από μια λίστα, παίρνουμε τα ΠΡΩΤΑ n σημεία του Y0 και μετράμε:
 *   - direct: το άμεσο άθροισμα πάνω σε όλα τα ζεύγη, παράλληλα (OpenMP),
 *   - bh:     χτίσιμο + κέντρα + walk του Barnes-Hut, παράλληλα (OpenMP),
 * και το σφάλμα του Barnes-Hut απέναντι στο άμεσο (που είναι ακριβές).
 *
 * Χρήση:  OMP_NUM_THREADS=4 ./omp/direct data/k49_norm_10NN > results/direct_vs_bh.csv
 */
#include "data.h"
#include "bh.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <omp.h>

static double now(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return t.tv_sec + 1e-9 * t.tv_nsec;
}

/* Άμεσο άθροισμα: για κάθε i, όλα τα j != i. Κάθε i γράφει μόνο το Frep[2i],
 * το Z με reduction. Κόστος n(n-1) ζεύγη. */
static double direct_repulsion(int64_t n, const double *Y, double *Frep) {
  double Z = 0;
  #pragma omp parallel for schedule(static) reduction(+:Z)
  for (int64_t i = 0; i < n; i++) {
    double fx = 0, fy = 0, xi = Y[2*i], yi = Y[2*i + 1];
    for (int64_t j = 0; j < n; j++) {
      if (j == i) continue;
      double dx = xi - Y[2*j], dy = yi - Y[2*j + 1];
      double w = 1.0 / (1.0 + dx*dx + dy*dy);
      Z  += w;
      fx += w * w * dx;
      fy += w * w * dy;
    }
    Frep[2*i] = fx;  Frep[2*i + 1] = fy;
  }
  #pragma omp parallel for
  for (int64_t k = 0; k < 2 * n; k++) Frep[k] /= Z;
  return Z;
}

/* Επαναλαμβάνει μια μέτρηση ώστε να πάρει τουλάχιστον ~0.2 s, και κρατά τον
 * καλύτερο χρόνο (μικρά n τελειώνουν σε μικροδευτερόλεπτα: θόρυβος). */
#define REPEAT_MIN_TIME 0.2

int main(int argc, char **argv) {
  if (argc != 2) { fprintf(stderr, "usage: %s data/name\n", argv[0]); return 1; }
  state_t S;
  if (read_state(argv[1], &S)) return 1;
  int64_t N = S.n;
  double theta = S.theta;
  int m = 16;

  int64_t sizes[] = { 100, 200, 300, 400, 500, 750, 1000, 2000, 4000, 8000, 16000, 32000, 0 };
  double *Fd = malloc(2 * N * sizeof *Fd), *Fb = malloc(2 * N * sizeof *Fb);

  printf("threads,n,t_direct,t_bh,speedup_bh,err_Frep_rel,err_Z_rel\n");
  for (int s = 0; ; s++) {
    int64_t n = sizes[s] ? sizes[s] : N;          /* η λίστα, και στο τέλος όλα */
    if (n > N) continue;

    double best_d = 1e30, best_b = 1e30, Zd = 0, Zb = 0, spent;
    spent = 0;
    do {                                           /* άμεσο */
      double t0 = now();
      Zd = direct_repulsion(n, S.Y0, Fd);
      double t = now() - t0;
      if (t < best_d) best_d = t;
      spent += t;
    } while (spent < REPEAT_MIN_TIME);
    spent = 0;
    do {                                           /* Barnes-Hut */
      double t0 = now();
      Tree *tr = bh_build(n, S.Y0, m);
      bh_centers(tr);
      Zb = bh_repulsion(tr, S.Y0, theta, Fb);
      double t = now() - t0;
      bh_free(tr);
      if (t < best_b) best_b = t;
      spent += t;
    } while (spent < REPEAT_MIN_TIME);

    double err = 0, mx = 0;
    for (int64_t k = 0; k < 2 * n; k++) {
      err = fmax(err, fabs(Fb[k] - Fd[k]));
      mx  = fmax(mx, fabs(Fd[k]));
    }
    printf("%d,%lld,%.6f,%.6f,%.2f,%.2e,%.2e\n", omp_get_max_threads(), (long long)n,
           best_d, best_b, best_d / best_b, err / mx, fabs(Zb - Zd) / Zd);
    fflush(stdout);
    fprintf(stderr, "n=%-6lld direct %.4f s | BH %.4f s | BH %.1fx ταχύτερο\n",
            (long long)n, best_d, best_b, best_d / best_b);
    if (!sizes[s]) break;
  }
  return 0;
}
