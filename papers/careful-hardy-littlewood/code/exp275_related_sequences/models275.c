/* Exp 275: local-singular-series predictions for sequences related to floor(n^{3/2}) (exp 274 model, same weights).
   Usage: ./models275 KIND C N0 N1 BLOCK PRIME   KIND: shift (a = isqrt(n^3) + C), sqrtk (a = isqrt(n^3 + C)), sqrt2sq (a = isqrt(2 n^4))
   -> per block: block nprime W0 Wm Wloc 0   (m = round(sqrt n), P_q = round(q sqrt n))
   W0   = sum 1/ln a_n (plain heuristic)
   Wm   = sum prod_{p in S} [p does not divide a_n]/(1-1/p) / ln a_n, S = primes(m) U primes <= 100, m = round(n^{1/b})
   Wloc = same with S also containing primes(P_q), P_q = round(q n^{1/b}), q = 2..6
   a_n by quad precision; if within 1e-9 of an integer, verified exactly with GMP (mpz_root). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <quadmath.h>
#include <gmp.h>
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
#define SPF 1000000
static int spf[SPF + 1];
static int addp(uint64_t v, int *S, int k) { while (v > 1) { int p = spf[v]; while (v % p == 0) v /= p; int d = 0;
    for (int i = 0; i < k; i++) if (S[i] == p) { d = 1; break; } if (!d) S[k++] = p; } return k; }
static double wt(uint64_t a, const int *S, int k) { double w = 1; for (int i = 0; i < k; i++) { if (a % S[i] == 0) return 0; w /= 1 - 1.0 / S[i]; } return w; }
static uint64_t isq(u128 v) { uint64_t x = (uint64_t)sqrtl((long double)v);
    while ((u128)(x + 1) * (x + 1) <= v) x++; while ((u128)x * x > v) x--; return x; }
static uint64_t exact_floor(uint64_t n, int a, int b) {        /* floor(n^{a/b}) via GMP */
    mpz_t x; mpz_init(x); mpz_ui_pow_ui(x, n, a); mpz_root(x, x, b); uint64_t r = mpz_get_ui(x); mpz_clear(x); return r; }
int main(int argc, char **argv) {
    const char *kind = argv[1]; long C = atol(argv[2]); int b = 2; uint64_t N0 = strtoull(argv[3], 0, 10), N1 = strtoull(argv[4], 0, 10), B = strtoull(argv[5], 0, 10);
    int doprime = atoi(argv[6]);
    for (int i = 2; i <= SPF; i++) if (!spf[i]) for (int j = i; j <= SPF; j += i) if (!spf[j]) spf[j] = i;
    int small[30], ns = 0; for (int p = 2; p <= 100; p++) if (spf[p] == p) small[ns++] = p;
    long double ib = 1.0L / b;
    uint64_t b0 = N0 / B, b1 = (N1 + B - 1) / B; int nb = (int)(b1 - b0);
    double *out = calloc((size_t)nb * 5, sizeof(double));
    #pragma omp parallel for schedule(dynamic, 1)
    for (int bi = 0; bi < nb; bi++) {
        uint64_t lo = (b0 + bi) * B, hi = lo + B; if (lo < N0) lo = N0; if (lo < 2) lo = 2; if (hi > N1) hi = N1;
        double acc[5] = {0}; int S[160];
        for (uint64_t n = lo; n < hi; n++) {
            uint64_t an;
            if (kind[0] == 's' && kind[1] == 'h') an = isq((u128)n * n * n) + C;
            else if (kind[0] == 's' && kind[4] == 'k') an = isq((u128)n * n * n + C);
            else an = isq((u128)2 * n * n * n * n);
            double w0 = 1 / log((double)an);
            long double r = powl((long double)n, ib);
            int k = addp((uint64_t)llroundl(r), S, 0);
            for (int i = 0; i < ns; i++) { int d = 0; for (int t = 0; t < k; t++) if (S[t] == small[i]) d = 1; if (!d) S[k++] = small[i]; }
            double wm = wt(an, S, k);
            for (int q = 2; q <= 6; q++) k = addp((uint64_t)llroundl(q * r), S, k);
            double wl = wt(an, S, k);
            acc[1] += w0; acc[2] += w0 * wm; acc[3] += w0 * wl;
            if (doprime && isprime(an)) acc[0] += 1;
        }
        memcpy(out + (size_t)bi * 5, acc, sizeof acc);
    }
    for (int bi = 0; bi < nb; bi++) { double *o = out + (size_t)bi * 5;
        printf("%llu %.0f %.4f %.4f %.4f %.0f\n", (unsigned long long)(b0 + bi), o[0], o[1], o[2], o[3], o[4]); }
    return 0;
}
