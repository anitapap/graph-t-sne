#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include "data.h"
#include "repel.h"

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

    // ΦΟΡΤΩΣΗ: αντίγραψε από το test.c τις γραμμές που φορτώνουν
    // το state (S) και το reference (R). Δεν χρειάζεται ο γράφος.
    graph_t W; state_t S; ref_t R;
    if (read_graph(argv[1], &W) || read_state(argv[1], &S) || read_ref(argv[1], &R))
    return 1;

    int64_t n = S.n;
    double *Frep = malloc(2 * n * sizeof(double));

    double t0 = now();
    double Z = repulsion_naive(n, S.Y0, Frep);
    double t1 = now();

    double maxFref = 0.0, maxerr = 0.0;
    for (int64_t i = 0; i < 2 * n; i++) {
        double a = fabs(R.Frep[i]);
        double e = fabs(Frep[i] - R.Frep[i]);
        if (a > maxFref) maxFref = a;
        if (e > maxerr) maxerr = e;
    }

    printf("%.6f\n", t1 - t0);                      /* χρόνος (s), μόνο αυτή η γραμμή για το sort */
    fprintf(stderr, "Z = %.10g, Z_ref = %.10g, διαφορά = %.4f%%\n",
            Z, R.Z, 100.0 * (Z - R.Z) / R.Z);
    fprintf(stderr, "max|F_ref| = %.6g, max|F - F_ref| = %.6g\n", maxFref, maxerr);

    free(Frep);
    return 0;
}