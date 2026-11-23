#ifndef BH_H
#define BH_H
#include <stdint.h>

typedef struct Node Node;

// Χτίζει το quadtree των n σημείων Y (2 τιμές ανά σημείο). Επιστρέφει τη ρίζα.
Node *bh_build(int64_t n, const double *Y);

// Για κάθε σημείο περπατάει το δέντρο. Γράφει στο Frep (2n τιμές, ήδη διαιρεμένο
// με Z) και επιστρέφει το Z.
double bh_repulsion(const Node *root, int64_t n, const double *Y, double theta, double *Frep);

void bh_free(Node *root);

#endif