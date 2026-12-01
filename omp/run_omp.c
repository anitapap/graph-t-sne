/* run_omp.c -- όπως το run_serial.c, με τις εκδόσεις OpenMP των συναρτήσεων.
 * Ο αριθμός νημάτων ορίζεται από έξω:  OMP_NUM_THREADS=4 ./omp/run_omp data/...
 * Η γραμμή CSV έχει δύο στήλες μπροστά: μοντέλο (omp) και νήματα (p). */
#include "data.h"
#include "prob.h"
#include "attract.h"
#include "bh.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <omp.h>      // omp_get_max_threads
 
static double now(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return t.tv_sec + 1e-9 * t.tv_nsec;
}
 
// Βήμα 4: η κλίση G = 4 (Fattr - Frep). Το Frep είναι ήδη διαιρεμένο με Z.
static void gradient(int64_t n, const double *Fattr, const double *Frep, double *G) {
  #pragma omp parallel for
  for (int64_t k = 0; k < 2 * n; k++) G[k] = 4.0 * (Fattr[k] - Frep[k]);
}
 
// Γράφει έναν πίνακα double σε δυαδικό αρχείο <prefix>_<name>.bin
static void save(const char *prefix, const char *name, const double *a, int64_t count) {
  char path[512];
  snprintf(path, sizeof path, "%s_%s.bin", prefix, name);
  FILE *f = fopen(path, "wb");
  if (!f) { perror(path); return; }
  fwrite(a, sizeof *a, count, f);
  fclose(f);
}
 
int main(int argc, char **argv) {
  if (argc < 2 || argc > 5) {
    fprintf(stderr, "usage: %s data/name [theta] [leaf_capacity] [output_prefix]\n", argv[0]);
    return 1;
  }
 
  graph_t W; state_t S; ref_t R;
  if (read_graph(argv[1], &W) || read_state(argv[1], &S) || read_ref(argv[1], &R))
    return 1;
  //if (read_graph(argv[1], &W) || read_state(argv[1], &S))   // γράφος και Y0 είναι υποχρεωτικά
    //return 1;                                               // χωρίς αυτά δεν τρέχει τίποτα
  //int have_ref = (read_ref(argv[1], &R) == 0);              // 1 αν υπάρχει το -ref.mat, 0 αν όχι (π.χ. νέος γράφος)
 
  int64_t n = W.n;
  double theta = (argc >= 3) ? atof(argv[2]) : S.theta;
  int m        = (argc >= 4) ? atoi(argv[3]) : 16;
 
  double *beta  = malloc(n * sizeof *beta);
  double *P     = malloc(W.nnz * sizeof *P);
  double *Fattr = malloc(2 * n * sizeof *Fattr);
  double *Frep  = malloc(2 * n * sizeof *Frep);
  double *G     = malloc(2 * n * sizeof *G);
 
  double t0 = now();
  compute_P(&W, S.u, beta, P);
  double t1 = now();
  attraction(&W, P, S.Y0, Fattr);
  double t2 = now();
  Tree *tree = bh_build(n, S.Y0, m);
  double t3 = now();
  bh_centers(tree);
  double t3c = now();
  double Z = bh_repulsion(tree, S.Y0, theta, Frep);
  double t4 = now();
  gradient(n, Fattr, Frep, G);
  double t5 = now();
  bh_free(tree);
 
  // Έλεγχοι ορθότητας απέναντι στο reference
  double errB = 0, errF = 0, errR = 0, maxFref = 0;
  for (int64_t i = 0; i < n; i++) errB = fmax(errB, fabs(beta[i] - R.beta[i]));
  for (int64_t k = 0; k < 2 * n; k++) {
    errF    = fmax(errF, fabs(Fattr[k] - R.Fattr[k]));
    errR    = fmax(errR, fabs(Frep[k]  - R.Frep[k]));
    maxFref = fmax(maxFref, fabs(R.Frep[k]));
  }
  double errZ = fabs(Z - R.Z) / R.Z;
 
  int p = omp_get_max_threads();   /* πόσα νήματα: από το OMP_NUM_THREADS */
  fprintf(stderr, "%s: n=%lld nnz=%lld theta=%.2f m=%d threads=%d\n",
          argv[1], (long long)n, (long long)W.nnz, theta, m, p);
  fprintf(stderr, "  P %.3f s | attr %.3f s | build %.3f s | centers %.3f s | walk %.3f s | grad %.3f s\n",
          t1 - t0, t2 - t1, t3 - t2, t3c - t3, t4 - t3c, t5 - t4);
  fprintf(stderr, "  err beta %.2e | err Fattr %.2e | err Frep (σχετικό) %.2e | err Z (σχετικό) %.2e\n",
          errB, errF, errR / maxFref, errZ);
   // Έλεγχοι ορθότητας απέναντι στο reference (μόνο αν υπάρχει)
  //double errB = NAN, errF = NAN, errR = NAN, maxFref = 1, errZ = NAN;  // χωρίς αναφορά τα σφάλματα μένουν nan
  //if (have_ref) {                                                       // υπάρχει -ref.mat: κάνε τη σύγκριση
    //errB = 0; errF = 0; errR = 0; maxFref = 0;                          // μηδενισμός πριν τα max
   // for (int64_t i = 0; i < n; i++) errB = fmax(errB, fabs(beta[i] - R.beta[i]));   // μέγιστο σφάλμα β
   // for (int64_t k = 0; k < 2 * n; k++) {
     // errF    = fmax(errF, fabs(Fattr[k] - R.Fattr[k]));               // μέγιστο σφάλμα έλξης
    //  errR    = fmax(errR, fabs(Frep[k]  - R.Frep[k]));                // μέγιστο σφάλμα άπωσης
   //   maxFref = fmax(maxFref, fabs(R.Frep[k]));                        // για το σχετικό σφάλμα άπωσης
  //  }
  //  errZ = fabs(Z - R.Z) / R.Z;                                         // σχετικό σφάλμα Z
//  }                                                                     // τα fprintf από κάτω μένουν ίδια
  if (argc == 5) {
    save(argv[4], "beta",  beta,  n);
    save(argv[4], "Fattr", Fattr, 2 * n);
    save(argv[4], "Frep",  Frep,  2 * n);
    save(argv[4], "grad",  G,     2 * n);
    char path[512];
    snprintf(path, sizeof path, "%s_Z.txt", argv[4]);
    FILE *f = fopen(path, "w");
    if (f) { fprintf(f, "%.17g\n", Z); fclose(f); }
  }
 
  // Μία γραμμή CSV
  printf("omp,%d,%s,%lld,%lld,%.2f,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.2e,%.2e,%.2e,%.2e\n",
         p, argv[1], (long long)n, (long long)W.nnz, theta, m,
         t1 - t0, t2 - t1, t3 - t2, t3c - t3, t4 - t3c, t5 - t4, t5 - t0,
         errB, errF, errR / maxFref, errZ);
 
  return 0;
}
 
