#include <stdio.h>
#include <stdlib.h>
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

    for (int r = 0; r < 5; r++) {
        double t0 = now();
        bh_build_only(S.n, S.Y0);
        printf("%.6f\n", now() - t0);
    }
    return 0;
}