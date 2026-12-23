#include "print_matr.h"
#include <stdio.h>


void print_matr(double **A, int l, int n, int m) {
int i, j;

if (l > m) l = m;
if (n > m) n = m;

for (i = 0; i < l; i++) { for (j = 0; j < n; j++) printf("%.3f ", A[i][j]); printf("\n"); }

return;
}

void print_string(double *x, int l) {
int i;

for (i = 0; i < l; i++) printf("%.3f ", x[i]);
printf("\n");

return;
}
