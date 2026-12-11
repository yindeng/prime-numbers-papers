// Exp 633: partition numbers p(n) mod l by the quadratic class e = ((1 - 24n)/l) in {-1, 0, +1}.
// p(n) mod l from Euler's pentagonal recurrence (one modulus per thread).  For n in (N0, N]: histogram of p(n) mod l
// per class.  Also zero counts by decade for all n <= N.
// Output: "H l e c_0 ... c_{l-1}"  (n in (N0, N]),   "Z l dec e count zeros".   Usage: pml633 N N0 l1 l2 ...
#include <stdio.h>
#include <stdlib.h>
#include <omp.h>
int main(int argc, char **argv) {
  long N = atol(argv[1]), N0 = atol(argv[2]); int nl = argc - 3;
  long ng = 0; long *g = malloc(sizeof(long) * 200000); int *sg = malloc(sizeof(int) * 200000);
  for (long k = 1;; k++) { long a = k * (3 * k - 1) / 2, b = k * (3 * k + 1) / 2; if (a > N) break; int s = (k & 1) ? 1 : -1;
    g[ng] = a; sg[ng++] = s; if (b <= N) { g[ng] = b; sg[ng++] = s; } }
  #pragma omp parallel for schedule(dynamic, 1)
  for (int i = 0; i < nl; i++) {
    int l = atoi(argv[i + 3]); int *leg = malloc(sizeof(int) * l); for (int r = 0; r < l; r++) leg[r] = -1; leg[0] = 0;
    for (int x = 1; x < l; x++) leg[x * x % l] = 1;
    unsigned char *p = malloc(N + 1); p[0] = 1; long (*z)[3] = calloc(20, sizeof *z), (*c)[3] = calloc(20, sizeof *c), (*h)[64] = calloc(3, sizeof *h);
    for (long n = 1; n <= N; n++) {
      long a = 0; for (long j = 0; j < ng && g[j] <= n; j++) a += sg[j] > 0 ? p[n - g[j]] : l - p[n - g[j]];
      p[n] = a % l;
      int d = 0; long t = n; while (t >= 10) { t /= 10; d++; }
      long m = ((1 - 24 * (n % l)) % l + l) % l; int e = leg[m] + 1;
      c[d][e]++; if (!p[n]) z[d][e]++; if (n > N0) h[e][p[n]]++; }
    #pragma omp critical
    { for (int e = 0; e < 3; e++) { printf("H %d %d", l, e - 1); for (int v = 0; v < l; v++) printf(" %ld", h[e][v]); printf("\n"); }
      for (int d = 0; d < 20; d++) for (int e = 0; e < 3; e++) if (c[d][e]) printf("Z %d %d %d %ld %ld\n", l, d, e - 1, c[d][e], z[d][e]); }
    free(p); }
  return 0; }
