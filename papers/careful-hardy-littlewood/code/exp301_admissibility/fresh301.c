/* Exp 301, POST HOC: the same statistics as hunt301 for f = floor(n sqrt2) and floor(n pi), on a disjoint range
   N0 < n <= N1, and for n + rev(n) the conditioned sums after removing the global mean.
   Usage: ./fresh301 N0 N1 MAXV > out  (lines "G f S X Sa1 Na1 ... Sa8 Na8") */
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "../../lib/primelab/omegaseg.h"
#define AM 9
static uint8_t *O;
int main(int argc, char **argv) {
    uint64_t N0 = strtoull(argv[1], 0, 10), N1 = strtoull(argv[2], 0, 10), MAXV = strtoull(argv[3], 0, 10);
    uint32_t *P; int np = omegaseg_primes(MAXV + 1, &P); O = malloc(MAXV + 1); omegaseg_window(0, MAXV + 1, O, P, np);
    printf("# fresh301 N0=%llu N1=%llu\n", (unsigned long long)N0, (unsigned long long)N1);
    for (int f = 0; f < 2; f++) {
        long double c = f ? 3.14159265358979323846264338327950288L : 1.41421356237309504880168872420969808L;
        int64_t S = 0, X = 0, Sa[AM] = {0}, Na[AM] = {0};
        #pragma omp parallel
        { int64_t lS = 0, lX = 0, lSa[AM] = {0}, lNa[AM] = {0};
          #pragma omp for schedule(static)
          for (uint64_t n = N0 + 1; n <= N1; n++) { uint64_t v = (uint64_t)floorl((long double)n * c); int lf = (O[v] & 1) ? -1 : 1, ln = (O[n] & 1) ? -1 : 1, a = O[n] < AM ? O[n] : 0;
              lS += lf; lX += ln * lf; if (a) { lSa[a] += lf; lNa[a]++; } }
          #pragma omp critical
          { S += lS; X += lX; for (int a = 0; a < AM; a++) { Sa[a] += lSa[a]; Na[a] += lNa[a]; } } }
        printf("G %d %lld %lld", f, (long long)S, (long long)X); for (int a = 1; a < AM; a++) printf(" %lld %lld", (long long)Sa[a], (long long)Na[a]); printf("\n"); fflush(stdout);
    }
    return 0;
}
