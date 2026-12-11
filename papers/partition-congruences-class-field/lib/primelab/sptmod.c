/* sptmod (moved from exp 703 spt703.c; one change: optional third argument, a comma-separated list of primes l,
   default 5,7,11,13 as before; output files unchanged; each l must be odd with 3 <= l <= 255). Exp 703: spt(n) and p(n) mod l (l = 5, 7, 11, 13) for n <= N, written as one byte per n to DIR/spt<l>.bin and
   DIR/p<l>.bin. spt(n) = n p(n) - N2(n)/2 (Andrews), with (q)_inf * sum N2(n) q^n
   = -2 sum_{m>=1} (-1)^m q^{m(3m+1)/2} (1 + q^m)/(1 - q^m)^2 (the second rank moment), and (1+x)/(1-x)^2 = sum (2k+1) x^k.
   Both series are divided by (q)_inf with Euler's pentagonal recurrence. usage: sptmod N DIR [l1,l2,...] */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int main(int argc, char **argv) {
  long N = atol(argv[1]); const char *dir = argv[2]; int L[64] = {5, 7, 11, 13}, nl = 4;
  if (argc > 3) { nl = 0; for (char *t = strtok(argv[3], ","); t && nl < 64; t = strtok(NULL, ",")) L[nl++] = atoi(t); }
  for (int i = 0; i < nl; i++) if (L[i] < 3 || L[i] > 255 || L[i] % 2 == 0) {   /* byte storage; (l+1)/2 = 1/2 needs l odd */
    fprintf(stderr, "sptmod: l = %d unsupported (need odd 3 <= l <= 255)\n", L[i]); return 2; }
  long *S = calloc(N + 1, sizeof(long));
  for (long m = 1; m * (3 * m + 1) / 2 <= N; m++) { long b = m * (3 * m + 1) / 2; int sg = (m & 1) ? -1 : 1;
    for (long k = 0; b + m * k <= N; k++) S[b + m * k] += -2 * sg * (2 * k + 1) % 1000000007; }
  #pragma omp parallel for
  for (int i = 0; i < nl; i++) { int l = L[i]; unsigned char *p = malloc(N + 1), *n2 = malloc(N + 1); p[0] = 1; n2[0] = 0;
    for (long n = 1; n <= N; n++) { long s = 0, t = S[n] % l;
      for (long k = 1;; k++) { long g1 = k * (3 * k - 1) / 2; if (g1 > n) break; int sg = (k & 1) ? 1 : -1;
        s += sg * p[n - g1]; t += sg * n2[n - g1]; long g2 = k * (3 * k + 1) / 2; if (g2 <= n) { s += sg * p[n - g2]; t += sg * n2[n - g2]; } }
      s %= l; if (s < 0) s += l; p[n] = s; t %= l; if (t < 0) t += l; n2[n] = t; }
    char fn[512]; int inv2 = (l + 1) / 2;
    sprintf(fn, "%s/spt%d.bin", dir, l); FILE *f = fopen(fn, "wb");
    for (long n = 0; n <= N; n++) { long v = ((n % l) * p[n] - (long)inv2 * n2[n]) % l; if (v < 0) v += l; fputc((int)v, f); } fclose(f);
    sprintf(fn, "%s/p%d.bin", dir, l); f = fopen(fn, "wb"); fwrite(p, 1, N + 1, f); fclose(f); }
  return 0; }
