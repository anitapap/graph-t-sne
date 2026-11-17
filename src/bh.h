#ifndef BH_H
#define BH_H

#include <stdint.h>

// Επιστρέφει το Z και γεμίζει το Frep (2n τιμές) με Barnes–Hut
double barnes_hut_repulsion(int64_t n, const double *Y, double theta, double *Frep);

#endif