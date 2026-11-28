/* par.h -- ένας μικρός "παράλληλος βρόχος" πάνω στα Pthreads.
 *
 * Στο OpenMP γράφαμε  #pragma omp parallel for schedule(dynamic, chunk).
 * Στα Pthreads αυτό δεν υπάρχει: τα νήματα φτιάχνονται με το χέρι.
 * Το par_for κάνει ακριβώς αυτό, μία φορά, για όλα τα αρχεία:
 *
 *     par_for(n, chunk, body, arg);
 *
 * τρέχει το body(lo, hi, tid, arg) για κομμάτια [lo, hi) του 0..n,
 * με δυναμική κατανομή: κάθε νήμα παίρνει το επόμενο ελεύθερο κομμάτι
 * μεγέθους chunk, μέχρι να τελειώσουν. tid = ο αριθμός του νήματος (0..p-1),
 * για να έχει κάθε νήμα δικό του χώρο (π.χ. δικό του μερικό Z).
 */
#ifndef PAR_H
#define PAR_H
#include <stdint.h>

typedef void (*par_body)(int64_t lo, int64_t hi, int tid, void *arg);

/* Πόσα νήματα: από τη μεταβλητή περιβάλλοντος NTHREADS,
 * αλλιώς όσοι επεξεργαστές βλέπει το σύστημα. */
int par_threads(void);

/* Παράλληλος βρόχος 0..n-1, σε κομμάτια των chunk, δυναμικά. */
void par_for(int64_t n, int64_t chunk, par_body body, void *arg);

#endif
