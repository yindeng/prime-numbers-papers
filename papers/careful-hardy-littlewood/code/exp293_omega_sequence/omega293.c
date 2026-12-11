/* Exp 293: Omega(n) and lambda(n) as sequences.
   Usage: ./omega293 NMAX HMAX KMAX
   Computes Omega(n) for 2 <= n <= NMAX+HMAX (segmented sieve, bytes in memory) and, at checkpoints 10^6, 10^7, ... <= NMAX:
   - mean and variance of Omega over 2 <= n <= N, covariances Cov(Omega(n), Omega(n+h)) for 1 <= h <= HMAX;
   - lambda autocorrelations A(h) = mean lambda(n) lambda(n+h), and mean lambda(n);
   and at N = NMAX: overlapping block counts of the lambda sequence for block length KMAX (serial test input), longest run. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
int main(int argc, char **argv) {
  if (argc < 4) { fprintf(stderr, "usage: %s NMAX HMAX KMAX\n", argv[0]); return 1; }
  long NMAX = atol(argv[1]); int HMAX = atoi(argv[2]); int KMAX = atoi(argv[3]);
  long M = NMAX + HMAX + 1;
  uint8_t *O = calloc(M + 1, 1);
  long R = (long)sqrt((double)M) + 2; char *c = calloc(R + 1, 1); long *P = malloc(sizeof(long) * R); int np = 0;
  for (long i = 2; i <= R; i++) if (!c[i]) { P[np++] = i; for (long j = i * i; j <= R; j += i) c[j] = 1; }
  const long S = 1 << 22;
  #pragma omp parallel
  { uint32_t *rem = malloc(sizeof(uint32_t) * S);
    #pragma omp for schedule(dynamic)
    for (long lo = 0; lo <= M; lo += S) {
      long hi = lo + S - 1; if (hi > M) hi = M;
      for (long n = lo; n <= hi; n++) rem[n - lo] = (uint32_t)n;
      for (int i = 0; i < np; i++) { long p = P[i]; if (p * p > hi) break;
        long s = ((lo + p - 1) / p) * p; if (s < p) s = p;
        for (long n = s; n <= hi; n += p) { uint32_t r = rem[n - lo]; int k = 0; while (r % p == 0) { r /= p; k++; } rem[n - lo] = r; O[n] += k; } }
      for (long n = lo; n <= hi; n++) if (n >= 2 && rem[n - lo] > 1) O[n]++;
    }
    free(rem); }
  printf("# omega293 NMAX=%ld HMAX=%d KMAX=%d\n", NMAX, HMAX, KMAX);
  /* checkpoints */
  long cps[16]; int nc = 0; for (long N = 1000000; N <= NMAX; N *= 10) cps[nc++] = N; if (nc == 0 || cps[nc - 1] != NMAX) cps[nc++] = NMAX;
  int64_t *SOO = calloc((size_t)(HMAX + 1), sizeof(int64_t)), *SLL = calloc((size_t)(HMAX + 1), sizeof(int64_t));
  int64_t S1 = 0, S2 = 0, SL = 0; long start = 2;
  for (int ci = 0; ci < nc; ci++) {
    long N = cps[ci];
    for (long n = start; n <= N; n++) { S1 += O[n]; S2 += (int64_t)O[n] * O[n]; SL += (O[n] & 1) ? -1 : 1; }
    #pragma omp parallel for schedule(dynamic)
    for (int h = 1; h <= HMAX; h++) {
      int64_t a = 0, l = 0;
      for (long b0 = start; b0 <= N; b0 += 65536) {
        long b1 = b0 + 65535; if (b1 > N) b1 = N; uint32_t aa = 0; int32_t ll = 0;
        for (long n = b0; n <= b1; n++) { aa += (uint32_t)O[n] * O[n + h]; ll += ((O[n] ^ O[n + h]) & 1); }
        a += aa; l += ll; }
      SOO[h] += a; SLL[h] += l; }
    start = N + 1;
    double cnt = (double)(N - 1), mu = S1 / cnt, var = S2 / cnt - mu * mu;
    printf("CHECK N=%ld mean=%.6f var=%.6f meanlambda=%+.7f\n", N, mu, var, SL / cnt);
    for (int h = 1; h <= HMAX; h++) {
      /* mean of Omega(n+h) over the shifted window differs negligibly; use the same mu */
      double cov = SOO[h] / cnt - mu * mu; double A = 1.0 - 2.0 * SLL[h] / cnt;
      printf("N=%ld h=%d cov=%.6f lamcorr=%+.7f\n", N, h, cov, A); }
  }
  /* serial test input at N = NMAX: overlapping counts of KMAX-blocks of the bit sequence b(n) = [lambda(n) = -1], n = 2..NMAX */
  if (KMAX > 0) {
    long nb = 1L << KMAX; int64_t *cntk = calloc(nb, sizeof(int64_t)); uint32_t w = 0, mask = (uint32_t)(nb - 1);
    long run = 0, best = 0; int prev = -1;
    for (long n = 2; n <= NMAX; n++) { int b = O[n] & 1; w = ((w << 1) | b) & mask; if (n - 2 + 1 >= KMAX) cntk[w]++;
      if (b == prev) run++; else { run = 1; prev = b; } if (run > best) best = run; }
    printf("LONGESTRUN %ld\n", best);
    for (long i = 0; i < nb; i++) printf("B%d %ld %ld\n", KMAX, i, (long)cntk[i]);
  }
  return 0;
}
