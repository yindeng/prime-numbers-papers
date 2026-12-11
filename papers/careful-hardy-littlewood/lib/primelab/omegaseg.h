/* primelab omegaseg.h (header-only): Omega(n) (prime factors with multiplicity) on a window [x0, x0+len) by
   segmented trial division by the primes up to sqrt(x0+len).
   From exp293 omega293.c (the sieve loop in main): same method (divide out each base prime p from its multiples,
   count the exponent, then +1 if a cofactor > 1 is left); generalised to a window start x0 and 64-bit cofactors.
   Usage:
     uint32_t *P; int np = omegaseg_primes(x0 + len, &P);
     omegaseg_window(x0, len, O, P, np);   // O[i] = Omega(x0 + i); Omega(0) = Omega(1) = 0
   omegaseg_window parallelises over segments with OpenMP when compiled with -fopenmp. */
#ifndef PRIMELAB_OMEGASEG_H
#define PRIMELAB_OMEGASEG_H
#include <stdint.h>
#include <stdlib.h>
#include <math.h>

static int omegaseg_primes(uint64_t xmax, uint32_t **out) {
    uint64_t R = (uint64_t)sqrtl((long double)xmax) + 2;
    char *c = calloc(R + 1, 1); uint32_t *P = malloc(sizeof(uint32_t) * (R / 2 + 2)); int np = 0;
    for (uint64_t i = 2; i <= R; i++) if (!c[i]) { P[np++] = (uint32_t)i; for (uint64_t j = i * i; j <= R; j += i) c[j] = 1; }
    free(c); *out = P; return np;
}

static void omegaseg_window(uint64_t x0, uint64_t len, uint8_t *O, const uint32_t *P, int np) {
    const uint64_t S = 1 << 22;
    #pragma omp parallel
    {
        uint64_t *rem = malloc(sizeof(uint64_t) * S);
        #pragma omp for schedule(dynamic)
        for (uint64_t off = 0; off < len; off += S) {
            uint64_t lo = x0 + off, cnt = (len - off < S) ? len - off : S, hi = lo + cnt - 1;
            for (uint64_t i = 0; i < cnt; i++) { rem[i] = lo + i; O[off + i] = 0; }
            for (int k = 0; k < np; k++) {
                uint64_t p = P[k]; if (p * p > hi) break;
                uint64_t s = ((lo + p - 1) / p) * p; if (s < p) s = p;
                for (uint64_t n = s; n <= hi; n += p) {
                    uint64_t r = rem[n - lo]; int e = 0;
                    while (r % p == 0) { r /= p; e++; }
                    rem[n - lo] = r; O[off + (n - lo)] += (uint8_t)e;
                }
            }
            for (uint64_t i = 0; i < cnt; i++) if (lo + i >= 2 && rem[i] > 1) O[off + i]++;
        }
        free(rem);
    }
}
#endif
