#include <stdio.h>
#include <stdlib.h>
#include <pthread.h>
#include <time.h>

static volatile double sink;

static void *work(void *arg) {
    double s = 0;
    for (long i = 0; i < 400000000L; i++)
        s += 1.0 / (i + 1.0);
    sink = s;
    return NULL;
}

int main(int argc, char **argv) {
    int T = argc > 1 ? atoi(argv[1]) : 1;
    pthread_t th[8];

    struct timespec a, b;
    clock_gettime(CLOCK_MONOTONIC, &a);
    for (int t = 0; t < T; t++)
        pthread_create(&th[t], NULL, work, NULL);
    for (int t = 0; t < T; t++)
        pthread_join(th[t], NULL);
    clock_gettime(CLOCK_MONOTONIC, &b);

    printf("%d νήματα: %.3f s\n", T,
           (b.tv_sec - a.tv_sec) + 1e-9 * (b.tv_nsec - a.tv_nsec));
    return 0;
}