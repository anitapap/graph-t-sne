#include "data.h"       // graph_t, state_t, ref_t, read_*
#include "prob.h"       // compute_P
#include "attract.h"    // attraction
#include "repel.h"      // repulsion_naive
#include "bh.h"         // barnes_hut_repulsion
#include <math.h>       // fabs, fmax
#include <stdio.h>      // printf
#include <stdlib.h>     // malloc, free, atof
#include <time.h>       // clock_gettime

static double now(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return t.tv_sec + 1e-9 * t.tv_nsec;
}

int main(int argc, char **argv) {
  if (argc < 2 || argc > 3) {
    fprintf(stderr, "usage: %s data/name [theta]\n", argv[0]);
    return 1;
  }

  graph_t W; state_t S; ref_t R;
  if (read_graph(argv[1], &W) || read_state(argv[1], &S) || read_ref(argv[1], &R))
    return 1;

  // Φάση P
  double *beta = malloc(W.n * sizeof *beta);
  double *P    = malloc(W.nnz * sizeof *P);

  double t = now();
  compute_P(&W, S.u, beta, P);
  t = now() - t;

  double errB = 0, sum = 0;
  for (int64_t i = 0; i < W.n; i++) errB = fmax(errB, fabs(beta[i] - R.beta[i]));
  for (int64_t k = 0; k < W.nnz; k++) sum += P[k];

  printf("%s: P σε %.3f s | max|β - β_ref| = %.2e | Σ p_ij = %.12f (πρέπει 1)\n",
         argv[1], t, errB, sum);

  // Φάση έλξης
  double *Fattr = malloc(2 * W.n * sizeof *Fattr);
  attraction(&W, P, S.Y0, Fattr);

  double errF = 0;
  for (int64_t k = 0; k < 2 * W.n; k++) errF = fmax(errF, fabs(Fattr[k] - R.Fattr[k]));

  printf("max|Fattr - Fattr_ref| = %.2e   (ours %.5f %.5f, ref %.5f %.5f)\n",
         errF, Fattr[0], Fattr[1], R.Fattr[0], R.Fattr[1]);

  // Φάση άπωσης: απλή, O(n²)
  double *Frep = malloc(2 * W.n * sizeof *Frep);
  double Z = repulsion_naive(W.n, S.Y0, Frep);

  double errR = 0;
  for (int64_t k = 0; k < 2 * W.n; k++) errR = fmax(errR, fabs(Frep[k] - R.Frep[k]));

  printf("Z = %.4f (ref %.4f) | max|Frep - Frep_ref| = %.3e\n", Z, R.Z, errR);

  // Φάση άπωσης: Barnes–Hut
  double theta = (argc == 3) ? atof(argv[2]) : 0.5;

  double maxFref = 0;
  for (int64_t k = 0; k < 2 * W.n; k++) maxFref = fmax(maxFref, fabs(R.Frep[k]));

  double *Fbh = malloc(2 * W.n * sizeof *Fbh);
  t = now();
  double Zbh = barnes_hut_repulsion(W.n, S.Y0, theta, Fbh);
  t = now() - t;

  double errBH = 0;
  for (int64_t k = 0; k < 2 * W.n; k++) errBH = fmax(errBH, fabs(Fbh[k] - R.Frep[k]));

  printf("Barnes-Hut θ=%.2f: Z = %.4f | max|Frep - Frep_ref| = %.3e | σχετικό = %.3e | %.3f s\n",
         theta, Zbh, errBH, errBH / maxFref, t);

  return 0;
}