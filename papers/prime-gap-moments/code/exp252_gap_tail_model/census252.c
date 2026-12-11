/* Exp 252 census: histogram of gaps p' - p for consecutive primes p < p' with p in [x0, x0+W),
   split into NSUB equal sub-windows by p. Odd-only segmented sieve, T threads (pthreads).
   Usage: census252 x0 W NSUB T > out.txt
   Output: lines "S sub g count" for every nonzero count, then "TOTAL primes".            */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <pthread.h>

#define GMAX 4096
#define SEG (1u << 25)            /* odd numbers per segment */
#define MARGIN 200000ULL          /* look-ahead past a chunk to find the next prime */

typedef unsigned long long u64;
static uint32_t *bp; static size_t nbp;   /* odd base primes up to sqrt(x0+W+MARGIN) */
static u64 X0, W; static int NSUB, T;
static u64 *hist;                          /* [T][NSUB][GMAX] */
static u64 *nprimes;                       /* [T] */

static void base_primes(u64 lim) {
    char *c = calloc(lim + 1, 1); nbp = 0;
    bp = malloc(sizeof(uint32_t) * (lim / 2 + 10));
    for (u64 i = 3; i <= lim; i += 2) if (!c[i]) { bp[nbp++] = (uint32_t)i; for (u64 j = i * i; j <= lim; j += 2 * i) c[j] = 1; }
    free(c);
}

typedef struct { int id; u64 a, b; } job;   /* start primes p in [a, b) */

static void *work(void *arg) {
    job *J = arg; u64 *H = hist + (size_t)J->id * NSUB * GMAX; u64 cnt = 0;
    unsigned char *s = malloc(SEG);
    u64 lo = J->a | 1ULL;                    /* first odd >= a */
    u64 last = 0; int have = 0, done = 0;
    u64 subw = W / NSUB;
    while (!done) {
        u64 n = SEG; u64 hi = lo + 2 * n;    /* odd numbers lo, lo+2, ..., hi-2 */
        memset(s, 1, n);
        for (size_t i = 0; i < nbp; i++) {
            u64 p = bp[i]; if (p * p >= hi) break;
            u64 st = p * p; if (st < lo) { st = ((lo + p - 1) / p) * p; if (!(st & 1)) st += p; }
            for (u64 j = (st - lo) / 2; j < n; j += p) s[j] = 0;
        }
        for (u64 j = 0; j < n; j++) if (s[j]) {
            u64 q = lo + 2 * j; if (q < 3) continue;
            if (have) {
                u64 g = q - last; int sub = (int)((last - X0) / subw); if (sub >= NSUB) sub = NSUB - 1;
                if (g >= GMAX) { fprintf(stderr, "gap %llu too large\n", g); exit(1); }
                H[(size_t)sub * GMAX + g]++;
            }
            if (q >= J->b) { done = 1; break; }
            last = q; have = 1; cnt++;
        }
        lo = hi;
        if (!done && lo > J->b + MARGIN) { fprintf(stderr, "no prime found past chunk end\n"); exit(1); }
    }
    nprimes[J->id] = cnt; free(s); return NULL;
}

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: census252 x0 W NSUB T\n"); return 1; }
    X0 = strtoull(argv[1], 0, 10); W = strtoull(argv[2], 0, 10); NSUB = atoi(argv[3]); T = atoi(argv[4]);
    if (X0 < 3 || W % NSUB) { fprintf(stderr, "need x0 >= 3 and NSUB | W\n"); return 1; }
    base_primes((u64)sqrtl((long double)(X0 + W + MARGIN + 2 * (u64)SEG)) + 2);
    hist = calloc((size_t)T * NSUB * GMAX, sizeof(u64)); nprimes = calloc(T, sizeof(u64));
    pthread_t th[64]; job J[64];
    for (int i = 0; i < T; i++) { J[i].id = i; J[i].a = X0 + W / T * i; J[i].b = (i == T - 1) ? X0 + W : X0 + W / T * (i + 1);
        pthread_create(&th[i], 0, work, &J[i]); }
    for (int i = 0; i < T; i++) pthread_join(th[i], 0);
    u64 tot = 0;
    printf("# census252 x0=%llu W=%llu NSUB=%d\n", X0, W, NSUB);
    for (int sub = 0; sub < NSUB; sub++) for (int g = 0; g < GMAX; g++) {
        u64 c = 0; for (int i = 0; i < T; i++) c += hist[((size_t)i * NSUB + sub) * GMAX + g];
        if (c) printf("S %d %d %llu\n", sub, g, c);
    }
    for (int i = 0; i < T; i++) tot += nprimes[i];
    printf("TOTAL %llu\n", tot);
    return 0;
}
