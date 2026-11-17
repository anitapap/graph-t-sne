#include <stdio.h>

#define N 4

int main(void) {
  // 1. Βάρη W: 0 σημαίνει καμία σχέση
  double W[N][N] = {
    {0, 3, 1, 0},
    {3, 0, 2, 0},
    {1, 2, 0, 1},
    {0, 0, 1, 0}
  };

  // 2. p_{j|i} = w_ij / (άθροισμα βαρών του κόμβου i)
  double p[N][N], P[N][N];
  for (int i = 0; i < N; i++) {
    double row = 0;
    for (int j = 0; j < N; j++) row += W[i][j];
    for (int j = 0; j < N; j++) p[i][j] = W[i][j] / row;
  }

  // 3. Συμμετρικοποίηση: P_ij = (p_{j|i} + p_{i|j}) / (2N)
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++)
      P[i][j] = (p[i][j] + p[j][i]) / (2.0 * N);

  // 4. Έλεγχος: το άθροισμα όλων των P πρέπει να είναι 1
  double s = 0;
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++) s += P[i][j];
  printf("sum P = %.12f\n", s);

  // 5. Θέσεις των κόμβων στο επίπεδο
  double Y[N][2] = {{0, 0}, {1, 0}, {0, 1}, {1, 1}};

  // 6. w_ij = 1/(1 + d²) για κάθε ζεύγος και Z = άθροισμα όλων
  double w[N][N], Z = 0;
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++) {
      if (i == j) { w[i][j] = 0; continue; }
      double dx = Y[i][0] - Y[j][0], dy = Y[i][1] - Y[j][1];
      w[i][j] = 1.0 / (1.0 + dx*dx + dy*dy);
      Z += w[i][j];
    }

  // 7. Έλξη και άπωση για κάθε κόμβο
  for (int i = 0; i < N; i++) {
    double ax = 0, ay = 0, rx = 0, ry = 0;
    for (int j = 0; j < N; j++) {
      if (i == j) continue;
      double dx = Y[i][0] - Y[j][0], dy = Y[i][1] - Y[j][1];
      ax += P[i][j] * w[i][j] * dx;
      ay += P[i][j] * w[i][j] * dy;
      rx += w[i][j] * w[i][j] / Z * dx;
      ry += w[i][j] * w[i][j] / Z * dy;
    }
    printf("node %d: attr = (%.5f, %.5f)  rep = (%.5f, %.5f)\n",
           i, ax, ay, rx, ry);
  }
  return 0;
}