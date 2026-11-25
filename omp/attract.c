/* attract.c (OpenMP) -- η έλξη, παράλληλα.
 *
 * Ίδιος υπολογισμός με το serial/attract.c. Κάθε κόμβος i γράφει ΜΟΝΟ στο
 * δικό του Fattr[2i], Fattr[2i+1], άρα οι επαναλήψεις είναι ανεξάρτητες και
 * μοιράζονται στα νήματα χωρίς κλειδώματα.
 *
 * schedule(dynamic, 64): τα νήματα παίρνουν κομμάτια των 64 κόμβων, και όποιο
 * τελειώνει παίρνει το επόμενο. Έτσι ένα νήμα που έπεσε σε κόμβους με χιλιάδες
 * γείτονες δεν κρατάει πίσω τα άλλα.
 */
#include "attract.h"
 
void attraction(const graph_t *W, const double *P, const double *Y, double *Fattr) {
  #pragma omp parallel for schedule(dynamic, 64)
  for (int64_t i = 0; i < W->n; i++) {
    double fx = 0, fy = 0;                 /* δηλωμένα ΜΕΣΑ στον βρόχο: */
    double xi = Y[2*i], yi = Y[2*i + 1];   /* κάθε νήμα έχει τα δικά του */
 
    for (int64_t k = W->colptr[i]; k < W->colptr[i + 1]; k++) {
      int64_t j = W->row[k];
      double dx = xi - Y[2*j];
      double dy = yi - Y[2*j + 1];
      double w  = 1.0 / (1.0 + dx*dx + dy*dy);
 
      fx += P[k] * w * dx;
      fy += P[k] * w * dy;
    }
 
    Fattr[2*i]     = fx;
    Fattr[2*i + 1] = fy;
  }
}
 