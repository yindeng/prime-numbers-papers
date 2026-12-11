/* Exp 705: coefficients alpha(n) of Ramanujan's mock theta f(q) mod l, n <= N.
   f(q) = (1/(q)_inf) [1 + 4 sum_{m>=1} (-1)^m q^{m(3m+1)/2} / (1 + q^m)], 1/(1+x) = sum (-1)^k x^k.
   usage: mt705 N DIR l1,l2,...  -> DIR/a<l>.bin */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int main(int argc, char **argv) {
  long N = atol(argv[1]); const char *dir = argv[2]; int L[64], nl = 0;
  for (char *t = strtok(argv[3], ","); t && nl < 64; t = strtok(NULL, ",")) L[nl++] = atoi(t);
  for (int i = 0; i < nl; i++) if (L[i] < 3 || L[i] > 255) { fprintf(stderr, "mt705: need 3 <= l <= 255\n"); return 2; }
  long *S = calloc(N + 1, sizeof(long)); S[0] = 1;
  for (long m = 1; m * (3 * m + 1) / 2 <= N; m++) { long b = m * (3 * m + 1) / 2; int sg = (m & 1) ? -1 : 1;
    for (long k = 0; b + m * k <= N; k++) S[b + m * k] += 4 * sg * ((k & 1) ? -1 : 1); }
  #pragma omp parallel for
  for (int i = 0; i < nl; i++) { int l = L[i]; unsigned char *a = malloc(N + 1);
    for (long n = 0; n <= N; n++) { long t = S[n] % l;
      for (long k = 1;; k++) { long g1 = k * (3 * k - 1) / 2; if (g1 > n) break; int sg = (k & 1) ? 1 : -1;
        t += sg * a[n - g1]; long g2 = k * (3 * k + 1) / 2; if (g2 <= n) t += sg * a[n - g2]; }
      t %= l; if (t < 0) t += l; a[n] = t; }
    char fn[512]; sprintf(fn, "%s/a%d.bin", dir, l); FILE *f = fopen(fn, "wb"); fwrite(a, 1, N + 1, f); fclose(f); free(a); }
  return 0; }
