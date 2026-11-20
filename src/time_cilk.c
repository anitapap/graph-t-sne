#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include "data.h"
#include "bh.h"

static double now(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return t.tv_sec + 1e-9 * t.tv_nsec;
}

int main(int argc, char **argv) {
  if (argc < 2) {
    fprintf(stderr, "Χρήση: %s <φάκελος δεδομένων>\n", argv[0]);
    return 1;
  }

  graph_t W; state_t S;
  if (read_graph(argv[1], &W) || read_state(argv[1], &S))
    return 1;

  double *F  = malloc(2 * S.n * sizeof *F);   // έκδοση Cilk
  double *F2 = malloc(2 * S.n * sizeof *F2);  // σειριακή έκδοση, για έλεγχο

  // Χρονομέτρηση: 5 εκτελέσεις, ένας χρόνος ανά γραμμή στην έξοδο
  for (int r = 0; r < 5; r++) {
    double t0 = now();
    barnes_hut_repulsion_cilk(S.n, S.Y0, 0.5, F);
    printf("%.6f\n", now() - t0);
  }

  // Έλεγχος ορθότητας: σύγκριση με τη σειριακή έκδοση
  double Zc = barnes_hut_repulsion_cilk(S.n, S.Y0, 0.5, F);
  double Zs = barnes_hut_repulsion(S.n, S.Y0, 0.5, F2);

  double maxdiff = 0;
  for (int64_t k = 0; k < 2 * S.n; k++) {
    double e = fabs(F[k] - F2[k]);
    if (e > maxdiff) maxdiff = e;
  }

  fprintf(stderr, "max|ΔF| = %.3e\n", maxdiff);
  fprintf(stderr, "Z cilk=%.8g  Z serial=%.8g\n", Zc, Zs);

  free(F2);
  free(F);
  return 0;
}