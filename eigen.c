#include "eigen.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <pthread.h>
#include <time.h>

static double **A;
static int n, p, i_0 = 0, j_max, i_rot, j_rot, count_a, num_eigen;
static double C, S, a, b, M = 0, eps;
static double *diag, *subdiag, *eigen;
static pthread_barrier_t bar;
static time_t start, end;
static pthread_mutex_t mutex = PTHREAD_MUTEX_INITIALIZER;




static void* rotation(void *arg) {
int tid = *(int*)arg;
int j, j_loc_max;
double elem_j, elem_i, M_loc;

while (1) {

pthread_barrier_wait(&bar);
if (i_0 == n - 2) break;

pthread_barrier_wait(&bar);


j_loc_max = -1; M_loc = 0;

for (j = i_0 + 2 + tid ; j < n; j += p) {         //find max element
if (fabs(A[i_0][j]) > M_loc) {
M_loc = fabs(A[i_0][j]);
j_loc_max = j;
}
}

pthread_mutex_lock(&mutex);
if (M_loc > M) { j_max = j_loc_max; M = M_loc; }

pthread_mutex_unlock(&mutex);

pthread_barrier_wait(&bar);
pthread_barrier_wait(&bar);


for (j = tid; j < n; j += p) {
if (j != j_rot && j != i_rot) {
elem_j = A[j][j_rot];
elem_i = A[j][i_rot];
A[j][j_rot] = C * elem_j - S * elem_i;
A[j][i_rot] = S * elem_j + C * elem_i;
}
}
    
for (j = tid; j < n; j += p) {
if (j != j_rot && j != i_rot) {
elem_j = A[j_rot][j];
elem_i = A[i_rot][j];
A[j_rot][j] = C * elem_j - S * elem_i;
A[i_rot][j] = S * elem_j + C * elem_i;
}
}


pthread_barrier_wait(&bar);
pthread_barrier_wait(&bar);

}
    
return NULL;
}


static int tridiagonal(double **A_0, int n_0, int p_0) {
int i, j; double phi, Ajj, Aii, Aji;
int tids[p_0];
pthread_t threads[p_0];

n = n_0;
p = p_0;
A = A_0;  
 
for (i = 0; i < p; i++) {tids[i] = i; pthread_create(&threads[i], NULL, rotation, &tids[i]);}

start = time(NULL);

for (i_0 = 0; i_0 < n - 2; i_0++) {
while (1) {
    
    
j_max = -1;
M = 0;

pthread_barrier_wait(&bar);
pthread_barrier_wait(&bar);

pthread_barrier_wait(&bar);
if (j_max == -1 || M < eps) break;

            
i = j_max;
j = i_0;
Ajj = A[j][j];
Aii = A[i][i];
Aji = A[j][i];
phi = 0.5 * atan2(2.0 * Aji, Ajj - Aii);        //rotation
            
i_rot = i;
j_rot = j;
C = cos(phi);
S = sin(phi);
            
pthread_barrier_wait(&bar);
pthread_barrier_wait(&bar);

A[j][j] = C * C * Ajj - 2 * S * C * Aji + S * S * Aii;
A[i][i] = S * S * Ajj + 2 * S * C * Aji + C * C * Aii;
A[j][i] = 0;
A[i][j] = 0;

pthread_barrier_wait(&bar);

}
}

i_0 = n - 2;
pthread_barrier_wait(&bar);

end = time(NULL);
printf("\nTime = %lf sec\n", difftime(end, start));

for (i = 0; i < p; i++) pthread_join(threads[i], NULL);
 

diag = (double*)malloc(n * sizeof(double));
subdiag = (double*)malloc((n - 1) * sizeof(double));
  
for (i = 0; i < n; i++) diag[i] = A[i][i];
for (i = 0; i < n - 1; i++) subdiag[i] = A[i + 1][i];
    
return 1;
}


static int count_eigen(double h) {
double d, d_last;
int count, i;

d_last = diag[0] - h;
count = (d_last < 0) ? 1 : 0;

for (i = 1; i < n; i++) {
if (fabs(d_last) < eps) { d_last = (d_last >= 0) ? eps : -eps; }
d = (diag[i] - h) - (subdiag[i - 1] * subdiag[i - 1]) / d_last;
if (d < 0) count++;
d_last = d;
}

return count;
}

static void* bisection_func(void *arg) {
int tid = *(int*)arg;
int k, i, count; double l, r, mid;
    
for (k = tid; k < num_eigen; k += p) {
l = a;
r = b;
        
for (i = 0; i < 100; i++) {
if (fabs(r - l) < eps) break;
mid = 0.5 * (l + r);
count = count_eigen(mid);
if (count > count_a + k) r = mid; else l = mid;
}
        
eigen[k] = 0.5 * (l + r);
}
    
return NULL;
}

static int bisection(double a_0, double b_0) {
int count_b, i;
int tids[p];
pthread_t threads[p];

a = a_0;
b = b_0;
count_a = count_eigen(a);
count_b = count_eigen(b); 
num_eigen = count_b - count_a;

if (!num_eigen) return 0;
eigen = (double*)malloc(num_eigen* sizeof(double));
 
if (p > num_eigen) p = num_eigen;
    
for (i = 0; i < p; i++) { tids[i] = i; pthread_create(&threads[i], NULL, bisection_func, &tids[i]); }
    
for (i = 0; i < p; i++) pthread_join(threads[i], NULL);
    
return num_eigen;
}

int find_eigen(double **A_0, int n_0, double a_0, double b_0, int p_0, double* x, double eps_0) {
int i;
pthread_barrier_init(&bar, NULL, p_0 + 1);

eps = eps_0;

if (!tridiagonal(A_0, n_0, p_0)) return 0;
    
num_eigen = bisection(a_0, b_0);

for (i = 0; i < num_eigen; i++) x[i] = eigen[i];

free(diag); free(subdiag); free(eigen);
pthread_barrier_destroy(&bar);

return num_eigen;
}





