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
    if (argc < 3) {
        fprintf(stderr, "Χρήση: %s <φάκελος δεδομένων> <νήματα>\n", argv[0]);
        return 1;
    }

    graph_t W; state_t S; ref_t R;
    if (read_graph(argv[1], &W) || read_state(argv[1], &S) || read_ref(argv[1], &R))
        return 1;

    int nth = atoi(argv[2]);
    double theta = 0.5;
    int64_t n = S.n;

    double *F1 = malloc(2 * n * sizeof(double));   // σειριακή
    double *F2 = malloc(2 * n * sizeof(double));   // παράλληλη

    double t0 = now();
    double Z1 = barnes_hut_repulsion(n, S.Y0, theta, F1);
    double t1 = now() - t0;

    t0 = now();
    double Z2 = barnes_hut_repulsion_pthreads(n, S.Y0, theta, F2, nth);
    double t2 = now() - t0;

    double maxdiff = 0;
    for (int64_t k = 0; k < 2 * n; k++) {
        double e = fabs(F1[k] - F2[k]);
        if (e > maxdiff) maxdiff = e;
    }

    printf("νήματα=%d | χρόνος παράλληλης %.3f s | σειριακής %.3f s | "
           "max|ΔF| = %.3e | |ΔZ| = %.3e\n",
           nth, t2, t1, maxdiff, fabs(Z1 - Z2));

    free(F1);
    free(F2);
    return 0;
}