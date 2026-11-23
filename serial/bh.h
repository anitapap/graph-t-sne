#ifndef BH_H
#define BH_H
#include <stdint.h>
 
typedef struct Tree Tree;
 
// Χτίζει το quadtree των n σημείων Y (2 τιμές ανά σημείο).
// Ένα κελί με το πολύ leaf_capacity σημεία γίνεται φύλλο.
Tree *bh_build(int64_t n, const double *Y, int leaf_capacity);
 
// Για κάθε σημείο περπατάει το δέντρο. Γράφει στο Frep (2n τιμές, ήδη διαιρεμένο
// με Z) και επιστρέφει το Z. Το Y πρέπει να είναι αυτό που χτίστηκε το δέντρο.
double bh_repulsion(const Tree *t, const double *Y, double theta, double *Frep);
 
void bh_free(Tree *t);
 
#endif
 