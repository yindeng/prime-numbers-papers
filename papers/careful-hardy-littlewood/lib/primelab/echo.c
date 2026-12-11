/* primelab echo (moved unchanged from exp302 echo302.c; include paths adjusted for lib/primelab).
   Exp 302 B: variance inflation of S_a = sum_{n in W, Omega(n)=a} lambda(f(n)) predicted from multiplicative echoes,
   and measured.  Window W = [X1, X2).  f in {0: floor(n sqrt2), 1: floor(n pi), 2: floor(n^{3/2}), 3: n^2+1}.
   PREDICT mode (no lambda used): pairs n = e k < n' = d k in W, gcd(d,e) = 1, Omega(n) = Omega(n') = a, with
     f(e k) = r_e f(k) and f(d k) = r_d f(k) exactly (Beatty: r = d, e when {k alpha} < 1/d;  n^{3/2}: e = v^2, d = u^2,
     r = v^3, u^3 when the floors factor exactly), checked by exact integer arithmetic on the floors.  For such a pair
     lambda(f(n)) lambda(f(n')) = lambda(r_e r_d) = +1 (Omega(e) = Omega(d) inside one class).  Prints N_a and P_a
     (number of pairs); predicted Var(S_a) = N_a + 2 P_a.  n^2+1: no echoes (P_a = 0, printed for completeness).
   MEASURE mode: S_a and N_a (lambda of the values by segmented sieve for Beatty, Pollard for the others).
   Usage: echo predict|measure f X1 X2 > out */
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "omegaseg.h"
#include "pollard.h"
#define AM 9

static const long double AL[2] = {1.41421356237309504880168872420969808L, 3.14159265358979323846264338327950288L};
static uint64_t isqrt128(u128 x) { uint64_t r = (uint64_t)sqrtl((long double)x); while ((u128)r * r > x) r--; while ((u128)(r + 1) * (r + 1) <= x) r++; return r; }
static uint64_t fval(int f, uint64_t n) {
    if (f < 2) return (uint64_t)floorl((long double)n * AL[f]);
    if (f == 2) return isqrt128((u128)n * n * n);
    return n * n + 1;
}
int main(int argc, char **argv) {
    int predict = strcmp(argv[1], "predict") == 0; int f = atoi(argv[2]); uint64_t X1 = strtoull(argv[3], 0, 10), X2 = strtoull(argv[4], 0, 10);
    uint64_t W = X2 - X1; uint32_t *P; int np = omegaseg_primes(X2, &P);
    printf("# echo302 %s f=%d X1=%llu X2=%llu\n", argv[1], f, (unsigned long long)X1, (unsigned long long)X2);
    if (predict) {
        uint8_t *O = malloc(W); omegaseg_window(X1, W, O, P, np);
        int64_t Na[AM] = {0}, Pa[AM] = {0};
        for (uint64_t i = 0; i < W; i++) if (O[i] < AM) Na[O[i]]++;
        if (f < 2) {
            #pragma omp parallel
            { int64_t lP[AM] = {0};
              #pragma omp for schedule(dynamic, 65536)
              for (uint64_t k = 1; k < X2 / 2; k++) {
                  long double x = (long double)k * AL[f]; uint64_t fk = (uint64_t)floorl(x); long double th = x - (long double)fk;
                  uint64_t elo = (X1 + k - 1) / k; if (elo < 2) elo = 2; uint64_t dhi = (X2 - 1) / k;
                  long double lim = th > 0 ? 1.0L / th + 2 : 1e30L; if ((long double)elo >= lim) continue;
                  uint64_t dmax = dhi < (uint64_t)lim ? dhi : (uint64_t)lim;
                  for (uint64_t e = elo; e < dmax; e++) {
                      if (fval(f, e * k) != e * fk) continue;
                      int ae = O[e * k - X1];
                      for (uint64_t d = e + 1; d <= dmax; d++) {
                          if (O[d * k - X1] != ae || gcd64(d, e) != 1) continue;
                          if (fval(f, d * k) != d * fk) continue;
                          if (ae < AM) lP[ae]++;
                      }
                  }
              }
              #pragma omp critical
              { for (int a = 0; a < AM; a++) Pa[a] += lP[a]; } }
        } else if (f == 2) {
            #pragma omp parallel
            { int64_t lP[AM] = {0};
              #pragma omp for schedule(dynamic, 4096)
              for (uint64_t k = 1; k <= X2 / 4; k++) {
                  uint64_t fk = fval(2, k);
                  for (uint64_t v = 2; v * v * k < X2; v++) {
                      if (v * v * k < X1 && 2 * v * v * k < X1) continue;   /* need some u with u^2 k in W and u^2/v^2 < X2/X1 */
                      if (v * v * k >= X1 && fval(2, v * v * k) == v * v * v * fk) {
                          int ae = O[v * v * k - X1];
                          for (uint64_t u = v + 1; u * u * k < X2; u++) {
                              if (gcd64(u, v) != 1) continue;
                              if (O[u * u * k - X1] != ae) continue;
                              if (fval(2, u * u * k) != u * u * u * fk) continue;
                              if (ae < AM) lP[ae]++;
                          }
                      }
                  }
              }
              #pragma omp critical
              { for (int a = 0; a < AM; a++) Pa[a] += lP[a]; } }
        }
        for (int a = 1; a < AM; a++) printf("P %d %lld %lld\n", a, (long long)Na[a], (long long)Pa[a]);
    } else {
        pollard_init(); int64_t Sa[AM] = {0}, Na[AM] = {0}; const uint64_t B = 1ULL << 24;
        uint8_t *On = malloc(B); uint8_t *Ov = (f < 2) ? malloc((size_t)(B * 3.2) + 16) : NULL; uint32_t *PV; int npv = 0;
        if (f < 2) npv = omegaseg_primes(fval(f, X2) + 2, &PV);
        for (uint64_t n0 = X1; n0 < X2; n0 += B) {
            uint64_t len = (X2 - n0 < B) ? X2 - n0 : B; omegaseg_window(n0, len, On, P, np);
            if (f < 2) {
                uint64_t v0 = fval(f, n0), v1 = fval(f, n0 + len - 1); omegaseg_window(v0, v1 - v0 + 1, Ov, PV, npv);
                for (uint64_t i = 0; i < len; i++) { int a = On[i]; if (a < AM) { Na[a]++; Sa[a] += (Ov[fval(f, n0 + i) - v0] & 1) ? -1 : 1; } }
            } else {
                int64_t lS[AM], lN[AM]; memset(lS, 0, sizeof lS); memset(lN, 0, sizeof lN);
                #pragma omp parallel
                { int64_t pS[AM] = {0}, pN[AM] = {0};
                  #pragma omp for schedule(dynamic, 4096)
                  for (uint64_t i = 0; i < len; i++) { int a = On[i]; if (a < AM) { pN[a]++; pS[a] += (Omega(fval(f, n0 + i)) & 1) ? -1 : 1; } }
                  #pragma omp critical
                  { for (int a = 0; a < AM; a++) { lS[a] += pS[a]; lN[a] += pN[a]; } } }
                for (int a = 0; a < AM; a++) { Sa[a] += lS[a]; Na[a] += lN[a]; }
            }
        }
        for (int a = 1; a < AM; a++) printf("S %d %lld %lld\n", a, (long long)Na[a], (long long)Sa[a]);
    }
    return 0;
}
