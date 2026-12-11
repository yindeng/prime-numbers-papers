/* Exp 301: admissibility hunt.  For 2 <= n <= N and f in {floor(n sqrt2), floor(n pi), n XOR 1, rev(n), n + rev(n)}:
   S_all = sum lambda(f(n)), S_cross = sum lambda(n) lambda(f(n)), S_a = sum_{Omega(n)=a} lambda(f(n)) (a = 1..8),
   and residue-class sums R[q][r] = sum_{n = r mod q} lambda(f(n)) (q = 2..12).
   Structural prediction (rev, n+rev only), from the n whose trailing-zero-stripped part s is a palindrome:
     rev:     lambda(rev n) = lambda(s) = lambda(n)          -> D_cross += 1,              D_a += (-1)^a
     n+rev:   n + rev n = s (10^k + 1)                       -> D_cross += lambda(10^k+1), D_a += (-1)^a lambda(10^k+1)
   lambda from a table (lib omegaseg) up to MAXV.  Usage: ./hunt301 N MAXV > out */
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "../../lib/primelab/omegaseg.h"
#define AM 9
#define NF 5
static const char *NAME[NF] = {"floor(n*sqrt2)", "floor(n*pi)", "n XOR 1", "rev(n)", "n+rev(n)"};
static uint8_t *O;
static inline int lam(uint64_t m) { return (O[m] & 1) ? -1 : 1; }
static uint64_t rev(uint64_t n) { uint64_t r = 0; while (n) { r = r * 10 + n % 10; n /= 10; } return r; }
static uint64_t fval(int f, uint64_t n) {
    switch (f) { case 0: return (uint64_t)floorl((long double)n * 1.41421356237309504880168872420969808L);
                 case 1: return (uint64_t)floorl((long double)n * 3.14159265358979323846264338327950288L);
                 case 2: return n ^ 1ULL; case 3: return rev(n); default: return n + rev(n); }
}
int main(int argc, char **argv) {
    uint64_t N = strtoull(argv[1], 0, 10), MAXV = strtoull(argv[2], 0, 10);
    uint32_t *P; int np = omegaseg_primes(MAXV + 1, &P); O = malloc(MAXV + 1); omegaseg_window(0, MAXV + 1, O, P, np);
    printf("# hunt301 N=%llu MAXV=%llu\n", (unsigned long long)N, (unsigned long long)MAXV);
    for (int f = 0; f < NF; f++) {
        int64_t S = 0, X = 0, Sa[AM] = {0}, Na[AM] = {0}, R[13][12]; int64_t Rn[13][12]; memset(R, 0, sizeof R); memset(Rn, 0, sizeof Rn);
        #pragma omp parallel
        { int64_t lS = 0, lX = 0, lSa[AM] = {0}, lNa[AM] = {0}, lR[13][12], lRn[13][12]; memset(lR, 0, sizeof lR); memset(lRn, 0, sizeof lRn);
          #pragma omp for schedule(static)
          for (uint64_t n = 2; n <= N; n++) {
              uint64_t v = fval(f, n); if (v > MAXV || v < 1) continue;
              int lf = lam(v), ln = lam(n), a = O[n] < AM ? O[n] : 0;
              lS += lf; lX += ln * lf; if (a) { lSa[a] += lf; lNa[a]++; }
              for (int q = 2; q <= 12; q++) { lR[q][n % q] += lf; lRn[q][n % q]++; }
          }
          #pragma omp critical
          { S += lS; X += lX; for (int a = 0; a < AM; a++) { Sa[a] += lSa[a]; Na[a] += lNa[a]; }
            for (int q = 2; q <= 12; q++) for (int r = 0; r < q; r++) { R[q][r] += lR[q][r]; Rn[q][r] += lRn[q][r]; } } }
        int64_t Dx = 0, Da[AM] = {0};
        if (f >= 3) for (uint64_t n = 2; n <= N; n++) {
            uint64_t s = n; int k = 0; while (s % 10 == 0) { s /= 10; k++; }
            if (rev(s) != s) continue;
            int a = O[n] < AM ? O[n] : 0, sg = (O[n] & 1) ? -1 : 1;
            if (f == 3) { Dx += 1; if (a) Da[a] += sg; }
            else { uint64_t t = 1; for (int j = 0; j < k; j++) t *= 10; int l = lam(t + 1); Dx += l; if (a) Da[a] += sg * l; }
        }
        printf("F %d \"%s\" %lld %lld %lld", f, NAME[f], (long long)S, (long long)X, (long long)Dx);
        for (int a = 1; a < AM; a++) printf(" %lld %lld %lld", (long long)Sa[a], (long long)Na[a], (long long)Da[a]); printf("\n");
        for (int q = 2; q <= 12; q++) { printf("R %d %d", f, q); for (int r = 0; r < q; r++) printf(" %lld %lld", (long long)R[q][r], (long long)Rn[q][r]); printf("\n"); }
        fflush(stdout);
    }
    return 0;
}
