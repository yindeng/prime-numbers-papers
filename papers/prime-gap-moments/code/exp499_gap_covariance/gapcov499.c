/* Exp 499: lagged gap products over [A, B) split into NB blocks (OpenMP, one block per task).
   For every gap g_n = p_{n+1} - p_n whose left end p_n lies in [A, B), accumulate n, sum g, sum g^2,
   sum g_n g_{n+j} (j = 1..J, J = 6) and sum ln p_n. The sieve of each block runs past its right edge until
   J + 1 primes >= the edge are found, so every gap and every lagged product is counted exactly once
   whatever the number of blocks (the defect found in exp 497's census by review).
   Segmented odd-only sieve of Eratosthenes; base primes to sqrt(B) + margin by a bit-packed odd-only sieve.
   Usage: gapcov499 A B NB   (A >= 10^6, B - A >= NB * 10^6)
   Output, one line per block: "blk i lo hi n sumg sumg2 gg1 .. gg6 sumlnp" (integers exact in uint64). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#define J 6
#define SEG (1u << 25)          /* odd numbers per segment */

static uint32_t *bp; static size_t nbp;

static void base_primes(uint64_t lim) {
    uint64_t n = lim / 2 + 1;                  /* index i <-> 2i+1 */
    uint8_t *c = calloc(n / 8 + 1, 1);
    for (uint64_t i = 1; (2*i + 1)*(2*i + 1) <= lim; i++)
        if (!(c[i >> 3] >> (i & 7) & 1))
            for (uint64_t k = (2*i + 1)*(2*i + 1)/2; k < n; k += 2*i + 1) c[k >> 3] |= 1 << (k & 7);
    size_t cap = (size_t)(1.3*lim/log((double)lim)) + 100; bp = malloc(cap*sizeof *bp); nbp = 0;
    for (uint64_t i = 1; i < n; i++) if (!(c[i >> 3] >> (i & 7) & 1) && 2*i + 1 <= lim) bp[nbp++] = (uint32_t)(2*i + 1);
    free(c);
}

typedef struct { uint64_t n, s1, s2, gg[J + 1]; long double slnp; } acc_t;

static void run_block(uint64_t lo, uint64_t hi, acc_t *a) {
    uint8_t *seg = malloc(SEG);
    uint64_t ring[J + 2]; int have = 0;        /* last J+1 primes, ring[0] oldest */
    int after = 0;                             /* primes >= hi seen */
    memset(a, 0, sizeof *a);
    uint64_t start = lo | 1;                   /* odd */
    for (uint64_t s = start; after < J + 1; s += 2*(uint64_t)SEG) {
        uint64_t e = s + 2*(uint64_t)SEG;      /* odd numbers s, s+2, ..., e-2 */
        memset(seg, 0, SEG);
        for (size_t k = 0; k < nbp; k++) {
            uint64_t p = bp[k]; if (p*p >= e) break;
            uint64_t m = (s + p - 1)/p*p; if (m < p*p) m = p*p; if (!(m & 1)) m += p;
            for (uint64_t i = (m - s)/2; i < SEG; i += p) seg[i] = 1;
        }
        for (uint64_t i = 0; i < SEG && after < J + 1; i++) {
            if (seg[i]) continue;
            uint64_t q = s + 2*i; if (q < 3) continue;
            if (q >= hi) after++;
            /* q is the next prime; ring holds the previous primes, newest at ring[have-1] */
            if (have >= 1) {
                uint64_t pn = ring[have - 1], g = q - pn;
                if (pn >= lo && pn < hi) { a->n++; a->s1 += g; a->s2 += g*g; a->slnp += logl((long double)pn); }
                for (int j = 1; j <= J && j < have; j++) {   /* earlier gap g_{new-j} = ring[have-1-j+1]-ring[have-1-j] */
                    uint64_t p0 = ring[have - 1 - j], g0 = ring[have - j] - p0;
                    if (p0 >= lo && p0 < hi) a->gg[j] += g0*g;
                }
            }
            if (have < J + 1) ring[have++] = q;
            else { memmove(ring, ring + 1, J*sizeof *ring); ring[J] = q; }
        }
    }
    free(seg);
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: gapcov499 A B NB\n"); return 1; }
    uint64_t A = strtoull(argv[1], 0, 10), B = strtoull(argv[2], 0, 10); int NB = atoi(argv[3]);
    base_primes((uint64_t)sqrtl((long double)B + 1e7) + 10);
    acc_t *R = calloc(NB, sizeof *R);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int b = 0; b < NB; b++) run_block(A + (B - A)*(uint64_t)b/NB, A + (B - A)*(uint64_t)(b + 1)/NB, &R[b]);
    for (int b = 0; b < NB; b++) {
        printf("blk %d %llu %llu %llu %llu %llu", b, (unsigned long long)(A + (B - A)*(uint64_t)b/NB),
               (unsigned long long)(A + (B - A)*(uint64_t)(b + 1)/NB), (unsigned long long)R[b].n,
               (unsigned long long)R[b].s1, (unsigned long long)R[b].s2);
        for (int j = 1; j <= J; j++) printf(" %llu", (unsigned long long)R[b].gg[j]);
        printf(" %.12Le\n", R[b].slnp);
    }
    return 0;
}
