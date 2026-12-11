/* Exp 271 (copy of exp 270's models270.c, unchanged logic): model predictions (and optionally prime counts) for a_n = floor(n^c).
   Usage: ./models270 SPEC N0 N1 BLOCK PRIME     SPEC = a/b | sqrt2 | pi2 ; PRIME = 0|1
   Counts n in [N0, N1). Per block prints: block nprime W0 W1 W2a W2b W3 WL
   W0 = sum 1/ln a (plain heuristic)
   Each other model = sum over n of prod_{l in S} [l does not divide a] / (1-1/l) / ln a, with
     W1  : S = primes of m, m = round(n^(1/b))  (b = 2 for the irrational controls)
     W2a : S = primes of m  U  primes <= 30
     W2b : S = primes of m  U  primes <= 100
     W3  : S = W2b's set U primes of p_q = round(q n^(1/b)), q = 2..6
     WL  : S = primes <= 100 only (small-prime model, no m) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <quadmath.h>
#include <omp.h>
typedef unsigned __int128 u128;
static uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m) { return (u128)a * b % m; }
static uint64_t powmod(uint64_t a, uint64_t e, uint64_t m) { uint64_t r = 1; a %= m; while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; } return r; }
static int isprime(uint64_t n) {
    static const uint64_t sp[] = {2,3,5,7,11,13,17,19,23,29,31,37,41,43,47};
    if (n < 2) return 0;
    for (int i = 0; i < 15; i++) { if (n == sp[i]) return 1; if (n % sp[i] == 0) return 0; }
    uint64_t d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) { uint64_t x = powmod(sp[i], d, n); if (x == 1 || x == n - 1) continue;
        int ok = 0; for (int r = 1; r < s; r++) { x = mulmod(x, x, n); if (x == n - 1) { ok = 1; break; } } if (!ok) return 0; }
    return 1;
}
static u128 ipow(u128 x, int e) { u128 r = 1; while (e--) r *= x; return r; }
static uint64_t iroot(u128 v, int b) { uint64_t x = (uint64_t)powl((long double)v, 1.0L / b);
    while (ipow((u128)x + 1, b) <= v) x++; while (ipow((u128)x, b) > v) x--; return x; }
#define SPF 2000000
static int spf[SPF + 1];
static int small[32], nsmall30, nsmall100;
static int addprimes(uint64_t v, int *S, int k) {           /* add distinct primes of v to S */
    while (v > 1) { int p = spf[v]; while (v % p == 0) v /= p; int dup = 0;
        for (int i = 0; i < k; i++) if (S[i] == p) { dup = 1; break; } if (!dup) S[k++] = p; }
    return k;
}
static double weight(uint64_t a, const int *S, int k) { double w = 1;
    for (int i = 0; i < k; i++) { if (a % S[i] == 0) return 0; w /= (1 - 1.0 / S[i]); } return w; }

int main(int argc, char **argv) {
    const char *spec = argv[1]; uint64_t N0 = strtoull(argv[2], 0, 10), N1 = strtoull(argv[3], 0, 10), B = strtoull(argv[4], 0, 10);
    int doprime = atoi(argv[5]);
    int ra = 0, rb = 2; __float128 cq = 0;
    if (strchr(spec, '/')) { ra = atoi(spec); rb = atoi(strchr(spec, '/') + 1); }
    else if (!strcmp(spec, "sqrt2")) cq = sqrtq(2.0Q); else cq = M_PIq / 2;
    long double cl = (long double)cq;
    for (int i = 2; i <= SPF; i++) if (!spf[i]) for (int j = i; j <= SPF; j += i) if (!spf[j]) spf[j] = i;
    for (int p = 2; p <= 100; p++) if (spf[p] == p) { small[nsmall100++] = p; if (p <= 30) nsmall30++; }
    if (ra) {   /* exact floor needs n^a < 2^128 (review: 7/5 overflowed) */
        long double lim = powl(2.0L, 128.0L / ra);
        if ((long double)N1 >= lim) { fprintf(stderr, "N1 too large for exact n^%d in 128 bits (max %.0Lf)\n", ra, lim); return 1; }
    }
    uint64_t b0 = N0 / B, b1 = (N1 + B - 1) / B; int nb = (int)(b1 - b0);
    double *out = calloc((size_t)nb * 7, sizeof(double));
    #pragma omp parallel for schedule(dynamic, 1)
    for (int bi = 0; bi < nb; bi++) {
        uint64_t lo = (b0 + bi) * B, hi = lo + B; if (lo < N0) lo = N0; if (lo < 2) lo = 2; if (hi > N1) hi = N1;
        double acc[7] = {0};
        int S[128];
        for (uint64_t n = lo; n < hi; n++) {
            uint64_t a;
            if (ra) a = iroot(ipow(n, ra), rb);
            else { long double v = powl((long double)n, cl), fr = v - floorl(v);
                   a = (fr < 1e-2L || fr > 1 - 1e-2L) ? (uint64_t)floorq(powq((__float128)n, cq)) : (uint64_t)floorl(v); }
            double w0 = 1 / log((double)a);
            long double r = powl((long double)n, 1.0L / rb);
            uint64_t m = (uint64_t)llroundl(r);
            int k = addprimes(m, S, 0);
            double w1 = weight(a, S, k);
            int k2 = k; for (int i = 0; i < nsmall30; i++) { int d = 0; for (int t = 0; t < k2; t++) if (S[t] == small[i]) d = 1; if (!d) S[k2++] = small[i]; }
            double w2a = weight(a, S, k2);
            for (int i = nsmall30; i < nsmall100; i++) { int d = 0; for (int t = 0; t < k2; t++) if (S[t] == small[i]) d = 1; if (!d) S[k2++] = small[i]; }
            double w2b = weight(a, S, k2);
            int k3 = k2; for (int q = 2; q <= 6; q++) k3 = addprimes((uint64_t)llroundl(q * r), S, k3);
            double w3 = weight(a, S, k3);
            double wl = weight(a, small, nsmall100);
            acc[1] += w0; acc[2] += w0 * w1; acc[3] += w0 * w2a; acc[4] += w0 * w2b; acc[5] += w0 * w3; acc[6] += w0 * wl;
            if (doprime && isprime(a)) acc[0] += 1;
        }
        memcpy(out + (size_t)bi * 7, acc, sizeof acc);
    }
    for (int bi = 0; bi < nb; bi++) { double *o = out + (size_t)bi * 7;
        printf("%llu %.0f %.4f %.4f %.4f %.4f %.4f %.4f\n", (unsigned long long)(b0 + bi), o[0], o[1], o[2], o[3], o[4], o[5], o[6]); }
    return 0;
}
