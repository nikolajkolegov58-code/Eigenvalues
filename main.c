#include "eigen.h"
#include "matr.h"
#include "print_matr.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

int main(int argc, char** argv) {
int n, m, k, i, j, p, threads, num_eigen; double eps, a, b;
char* filename; 
double **A, *x;
FILE *fin; time_t start, end;
n = atoi(argv[1]);
m = atoi(argv[2]);
eps = atof(argv[3]);
a = atof(argv[4]);
b = atof(argv[5]);
k = atoi(argv[6]);
threads = atoi(argv[7]);
if (argc == 9) { filename = argv[8]; fin = fopen(filename, "r"); if (fin == NULL) return -1; }


A = (double **)malloc(n * sizeof(double *));
for (i = 0; i < n; i++) A[i] = (double *)malloc(n * sizeof(double));
x = (double *)malloc(n * sizeof(double));

if (argc == 9) for (i = 0; i < n; i++) for (j = 0; j < n; j++) fscanf(fin, "%lf", &A[i][j]);
else for (i = 0; i < n; i++) for (j = 0; j < n; j++) A[i][j] = f(k, n, i, j);

print_matr(A, n, n, m);
printf("\n");

start = time(NULL);

if (threads < 1) threads = 1;
if (threads > n) threads = n;
if (threads > 256) threads = 256;
p = threads;

num_eigen = find_eigen(A, n, a, b, p, x, eps);

end = time(NULL);


printf("%d eigenvalues found:\n", num_eigen);
print_string(x, num_eigen);

printf("\nTime = %lf sec\n", difftime(end, start));

for (i = 0; i < n; i++) free(A[i]);
free(A); free(x);
if (argc == 9) fclose(fin);

return 0;
}



















