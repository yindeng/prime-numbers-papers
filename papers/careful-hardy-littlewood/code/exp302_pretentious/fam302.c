/* Exp 302 A: the multiplicative family check.  Sequences g: 0 lambda; 1 lambda*chi_{-4} (g(2) = -1, g(p) = -chi_{-4}(p));
   2,3,4 random multiplicative (g(p) = hashed coin, seeds 1,2,3); 5 g5 (g(p) = -1 iff p ends in 3 or 7; pretentious, = chi_5
   except at 2, 5); 6 i.i.d. coins g(m) = hashed coin of m (seed 99; not multiplicative).  For n <= N:
   R q r : residue-class sums of g(n) (q = 2..12);  I: S_a = sum_{Omega(n)=a} g(n+1) (a = 1..6), C1 = sum g(n) g(n+1),
   C2 = sum g(n) g(2n+1);  E (n <= min(N, 1e6)): shares with g(2n) = g(2) g(n) and with g(n^2) = 1.
   Usage: ./fam302 N > out */
#include <stdio.h>
#include <string.h>
#include "../../lib/primelab/omegaseg.h"
static inline uint64_t mix(uint64_t z) { z += 0x9e3779b97f4a7c15ULL; z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; return z ^ (z >> 31); }
static inline int coin(uint64_t m, uint64_t seed) { return (mix(m * 1000003ULL + seed) & 1) ? -1 : 1; }
static uint32_t *spf;
static int gp(int t, uint64_t p) {   /* value at a prime */
    switch (t) { case 0: return -1; case 1: return p == 2 ? -1 : ((p % 4 == 1) ? -1 : 1);
                 case 2: case 3: case 4: return coin(p, t - 1); case 5: return (p % 10 == 3 || p % 10 == 7) ? -1 : 1; }
    return 0;
}
static int gval(int t, uint64_t m, int sq) {   /* g(m) (or g(m^2) if sq) for multiplicative t via spf */
    if (t == 6) return coin(sq ? m * m : m, 99);
    int v = 1; while (m > 1) { uint64_t p = spf[m]; int e = 0; while (m % p == 0) { m /= p; e++; } if (sq) e *= 2; if (e & 1) v *= gp(t, p); }
    return v;
}
int main(int argc, char **argv) {
    uint64_t N = strtoull(argv[1], 0, 10), M = 2 * N + 2;
    spf = calloc(M + 1, sizeof(uint32_t));
    for (uint64_t i = 2; i <= M; i++) if (!spf[i]) for (uint64_t j = i; j <= M; j += i) if (!spf[j]) spf[j] = (uint32_t)i;
    uint32_t *P; int np = omegaseg_primes(N + 1, &P); uint8_t *O = malloc(N + 2); omegaseg_window(0, N + 2, O, P, np);
    printf("# fam302 N=%llu\n", (unsigned long long)N);
    for (int t = 0; t < 7; t++) {
        int8_t *g = malloc(M + 1); 
        #pragma omp parallel for schedule(static)
        for (uint64_t m = 1; m <= M; m++) g[m] = (int8_t)gval(t, m, 0);
        int64_t R[13][12]; memset(R, 0, sizeof R); int64_t Sa[7] = {0}, Na[7] = {0}, C1 = 0, C2 = 0, Sall = 0;
        for (uint64_t n = 2; n <= N; n++) { Sall += g[n]; for (int q = 2; q <= 12; q++) R[q][n % q] += g[n];
            int a = O[n]; if (a >= 1 && a <= 6) { Sa[a] += g[n + 1]; Na[a]++; } C1 += g[n] * g[n + 1]; C2 += g[n] * g[2 * n + 1]; }
        int64_t e1 = 0, e2 = 0, ne = 0; uint64_t nE = N < 1000000 ? N : 1000000; for (uint64_t n = 1; n <= nE; n++) { ne++; e1 += (gval(t, 2 * n, 0) == gval(t, 2, 0) * gval(t, n, 0)); e2 += (gval(t, n, 1) == 1); }
        printf("T %d all %lld C1 %lld C2 %lld", t, (long long)Sall, (long long)C1, (long long)C2);
        for (int a = 1; a <= 6; a++) printf(" %lld %lld", (long long)Sa[a], (long long)Na[a]);
        printf(" E %lld %lld %lld\n", (long long)ne, (long long)e1, (long long)e2);
        for (int q = 2; q <= 12; q++) { printf("R %d %d", t, q); for (int r = 0; r < q; r++) printf(" %lld", (long long)R[q][r]); printf("\n"); }
        fflush(stdout); free(g);
    }
    return 0;
}
