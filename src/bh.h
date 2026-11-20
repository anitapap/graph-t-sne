#ifndef BH_H
#define BH_H

#include <stdint.h>
double barnes_hut_repulsion_pthreads(int64_t n, const double *Y, double theta,
                                     double *Frep, int nthreads);
// Επιστρέφει το Z και γεμίζει το Frep (2n τιμές) με Barnes–Hut
double barnes_hut_repulsion(int64_t n, const double *Y, double theta, double *Frep);
void bh_build_only(int64_t n, const double *Y);
double barnes_hut_repulsion_omp(int64_t n, const double *Y, double theta, double *Frep);

double barnes_hut_repulsion_cilk(int64_t n, const double *Y, double theta, double *Frep);
#endif

