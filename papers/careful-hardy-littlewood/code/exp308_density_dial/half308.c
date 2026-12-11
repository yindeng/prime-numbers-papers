/* Exp 308: S_A(x) = sum_{n<=x} (-1)^{# prime factors of n in A} (with multiplicity) for 13 prime sets A, at checkpoints x = k*4e6.
   Sets: 0 all primes (lambda); 1 p = 3 mod 4; 2..10 frac(p sqrt2) < 0.1..0.9; 11 frac(p sqrt3) < 1/2;
         12 {p : lambda(p+1) = +1} (only with selfref = 1; needs a lambda bitset up to X+1, from lib/primelab/omegaseg.h).
   Usage: ./half308 X selfref  ->  "C x S_0 ... S_12" (set 12 = 0 column of +1 sums if selfref = 0, i.e. S = x).
   Method: segmented trial division by primes <= sqrt(X); cofactor > 1 is prime.  Per n a 13-bit parity mask; per segment a mask
   histogram; segment sums are accumulated in order. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include "../../lib/primelab/omegaseg.h"
#define NSET 13
static uint8_t *LB; static int SELF;
static long double S2, S3;
static uint32_t mem(uint64_t p) {
    uint32_t m = 1; if (p % 4 == 3) m |= 2;
    long double f2 = fmodl((long double)p * S2, 1.0L), f3 = fmodl((long double)p * S3, 1.0L);
    for (int j = 0; j < 9; j++) if (f2 < 0.1L * (j + 1)) m |= 1u << (2 + j);
    if (f3 < 0.5L) m |= 1u << 11;
    if (SELF && !((LB[(p + 1) >> 3] >> ((p + 1) & 7)) & 1)) m |= 1u << 12;   /* LB bit = Omega odd; in A iff lambda(p+1) = +1 */
    return m;
}
int main(int argc, char **argv) {
    uint64_t X = strtoull(argv[1], 0, 10); SELF = atoi(argv[2]); S2 = sqrtl(2.0L); S3 = sqrtl(3.0L);
    const uint64_t S = 4000000ULL; uint64_t nseg = (X + S - 1) / S;
    if (SELF) {   /* bitset of Omega parity for n <= X+1 */
        uint64_t N = X + 2; LB = calloc(N / 8 + 1, 1); uint32_t *Pp; int npp = omegaseg_primes(N, &Pp);
        const uint64_t C = 100000000ULL; uint8_t *O = malloc(C);
        for (uint64_t lo = 1; lo < N; lo += C) { uint64_t len = (lo + C <= N) ? C : N - lo; omegaseg_window(lo, len, O, Pp, npp);
            for (uint64_t i = 0; i < len; i++) if (O[i] & 1) { uint64_t n = lo + i; LB[n >> 3] |= 1 << (n & 7); } }
        free(O);
    }
    uint64_t r = (uint64_t)sqrtl((long double)X); while (r * r > X) r--; while ((r + 1) * (r + 1) <= X) r++;
    char *isc = calloc(r + 1, 1); uint32_t *P = malloc(sizeof(uint32_t) * (r + 1)); uint32_t *PM = malloc(sizeof(uint32_t) * (r + 1)); int np = 0;
    for (uint64_t i = 2; i <= r; i++) if (!isc[i]) { P[np] = i; PM[np++] = mem(i); for (uint64_t k = i * i; k <= r; k += i) isc[k] = 1; }
    int64_t *SS = calloc(nseg * NSET, sizeof(int64_t));
    #pragma omp parallel
    {
        uint64_t *rem = malloc(S * 8); uint32_t *mk = malloc(S * 4); int64_t *H = malloc(sizeof(int64_t) << NSET);
        #pragma omp for schedule(dynamic)
        for (uint64_t s = 0; s < nseg; s++) {
            uint64_t lo = 1 + s * S, hi = lo + S; if (hi > X + 1) hi = X + 1; uint64_t len = hi - lo;
            for (uint64_t i = 0; i < len; i++) { rem[i] = lo + i; mk[i] = 0; }
            for (int q = 0; q < np; q++) {
                uint64_t p = P[q]; uint32_t bm = PM[q]; uint64_t st = ((lo + p - 1) / p) * p;
                for (uint64_t k = st - lo; k < len; k += p) { do { rem[k] /= p; mk[k] ^= bm; } while (rem[k] % p == 0); }
            }
            memset(H, 0, sizeof(int64_t) << NSET);
            for (uint64_t i = 0; i < len; i++) { uint32_t m = mk[i]; if (rem[i] > 1) m ^= mem(rem[i]); H[m]++; }
            for (uint32_t m = 0; m < (1u << NSET); m++) if (H[m]) for (int j = 0; j < NSET; j++) SS[s * NSET + j] += ((m >> j) & 1) ? -H[m] : H[m];
        }
        free(rem); free(mk); free(H);
    }
    printf("# half308 X=%llu selfref=%d segment=%llu sets: all mod4_3 sqrt2_0.1..0.9 sqrt3_0.5 selfref\n", (unsigned long long)X, SELF, (unsigned long long)S);
    int64_t cum[NSET] = {0};
    for (uint64_t s = 0; s < nseg; s++) {
        uint64_t hi = (s + 1) * S; if (hi > X) hi = X;
        printf("C %llu", (unsigned long long)hi); for (int j = 0; j < NSET; j++) { cum[j] += SS[s * NSET + j]; printf(" %lld", (long long)cum[j]); } printf("\n");
    }
    return 0;
}
