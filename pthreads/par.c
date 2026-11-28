/* par.c -- ο παράλληλος βρόχος με Pthreads (δες par.h). */
#include "par.h"
#include <pthread.h>
#include <stdatomic.h>
#include <stdlib.h>
#include <unistd.h>

int par_threads(void) {
  const char *s = getenv("NTHREADS");
  int p = s ? atoi(s) : (int)sysconf(_SC_NPROCESSORS_ONLN);
  return p > 0 ? p : 1;
}

/* Ό,τι μοιράζονται όλα τα νήματα ενός par_for. */
typedef struct {
  int64_t n, chunk;
  _Atomic int64_t next;    /* το επόμενο ελεύθερο κομμάτι. ATOMIC: δύο νήματα που
                              το αυξάνουν ταυτόχρονα παίρνουν σίγουρα διαφορετικές
                              τιμές, χωρίς κλείδωμα (mutex). */
  par_body body;
  void *arg;
} shared_t;

typedef struct { shared_t *sh; int tid; } worker_t;

/* Αυτό εκτελεί κάθε νήμα: "δώσε μου το επόμενο κομμάτι", μέχρι να τελειώσουν. */
static void *worker(void *p) {
  worker_t *w = p;
  shared_t *sh = w->sh;
  for (;;) {
    int64_t lo = atomic_fetch_add(&sh->next, sh->chunk);   /* πάρε κομμάτι */
    if (lo >= sh->n) break;                                /* τελείωσαν */
    int64_t hi = lo + sh->chunk < sh->n ? lo + sh->chunk : sh->n;
    sh->body(lo, hi, w->tid, sh->arg);
  }
  return NULL;
}

void par_for(int64_t n, int64_t chunk, par_body body, void *arg) {
  int p = par_threads();
  shared_t sh = { n, chunk > 0 ? chunk : 1, 0, body, arg };
  pthread_t *th = malloc(p * sizeof *th);
  worker_t  *wk = malloc(p * sizeof *wk);

  /* Φτιάχνουμε p-1 νέα νήματα. Το νήμα που κάλεσε το par_for δουλεύει κι
   * αυτό, ως νήμα 0, αντί να περιμένει άπραγο. */
  for (int t = 1; t < p; t++) {
    wk[t] = (worker_t){ &sh, t };
    pthread_create(&th[t], NULL, worker, &wk[t]);
  }
  wk[0] = (worker_t){ &sh, 0 };
  worker(&wk[0]);

  for (int t = 1; t < p; t++) pthread_join(th[t], NULL);   /* περίμενε όλα */
  free(th);
  free(wk);
}
