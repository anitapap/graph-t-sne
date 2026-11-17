#include <stdio.h>

#define N 4

int main(void) {
  // Γείτονες σε μορφή CSR: colptr, row, Pv
  int colptr[N + 1] = {0, 2, 4, 7, 8};
  int row[8]        = {1, 2,  0, 2,  0, 1, 3,  2};
  double Pv[8]      = {0.16875, 0.0625,  0.16875, 0.1125,  0.0625, 0.1125, 0.15625,  0.15625};

  // Θέσεις των κόμβων
  double Y[N][2] = {{0, 0}, {1, 0}, {0, 1}, {1, 1}};

  // Έλξη: μόνο για τις ακμές
  for (int i = 0; i < N; i++) {
    double ax = 0, ay = 0;

    for (int k = colptr[i]; k < colptr[i + 1]; k++) {
      int j = row[k];
      double dx = Y[i][0] - Y[j][0];
      double dy = Y[i][1] - Y[j][1];
      double w  = 1.0 / (1.0 + dx*dx + dy*dy);

      ax += Pv[k] * w * dx;
      ay += Pv[k] * w * dy;
    }

    printf("node %d: attr = (%.5f, %.5f)\n", i, ax, ay);
  }
  return 0;
}