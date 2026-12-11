/* Exp 269 run: primes and pairs (a, a+2) in a_n = floor(n^c), 2 <= n <= N,
   per block of n, with the HL and m-local predictions (pred269.txt).
   Usage: ./run269 SPEC N BLOCK   SPEC = 3/2 | 4/3 | sqrt2 | pi2
   Output per block: b nprime HLp MLp npair HLt MLt nguard */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <quadmath.h>
#include <omp.h>
typedef unsigned __int128 u128;
static const double C2 = 0.66016181584686957;

static uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m) { return (u128)a * b % m; }
static uint64_t powmod(uint64_t a, uint64_t e, uint64_t m) { uint64_t r = 1; a %= m; while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; } return r; }
static int isprime(uint64_t n) {
    static const uint64_t sp[] = {2,3,5,7,11,13,17,19,23,29,31,37,41,43,47};
    if (n < 2) return 0;
    for (int i = 0; i < 15; i++) { if (n == sp[i]) return 1; if (n % sp[i] == 0) return 0; }
    uint64_t d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) {
        uint64_t x = powmod(sp[i], d, n);
        if (x == 1 || x == n - 1) continue;
        int ok = 0; for (int r = 1; r < s; r++) { x = mulmod(x, x, n); if (x == n - 1) { ok = 1; break; } }
        if (!ok) return 0;
    }
    return 1;
}
static u128 ipow(u128 x, int e) { u128 r = 1; while (e--) r *= x; return r; }
static uint64_t iroot(u128 v, int b) {
    uint64_t x = (uint64_t)powl((long double)v, 1.0L / b);
    while (ipow((u128)x + 1, b) <= v) x++;
    while (ipow((u128)x, b) > v) x--;
    return x;
}
static int spf[200001];

int main(int argc, char **argv) {
    const char *spec = argv[1]; uint64_t N = strtoull(argv[2], 0, 10), B = strtoull(argv[3], 0, 10);
    int ra = 0, rb = 0; __float128 cq = 0; long double cl = 0;
    if (strchr(spec, '/')) { ra = atoi(spec); rb = atoi(strchr(spec, '/') + 1); }
    else if (!strcmp(spec, "sqrt2")) { cq = sqrtq(2.0Q); }
    else if (!strcmp(spec, "pi2")) { cq = M_PIq / 2; }
    cl = (long double)cq;
    for (int i = 2; i <= 200000; i++) if (!spf[i]) for (int j = i; j <= 200000; j += i) if (!spf[j]) spf[j] = i;
    int nb = (int)((N + B) / B);
    double *out = calloc((size_t)nb * 7, sizeof(double));
    #pragma omp parallel for schedule(dynamic, 1)
    for (int b = 0; b < nb; b++) {
        uint64_t lo = (uint64_t)b * B, hi = lo + B; if (lo < 2) lo = 2; if (hi > N + 1) hi = N + 1;
        double np = 0, hp = 0, mp = 0, nt = 0, ht = 0, mt = 0, ng = 0;
        for (uint64_t n = lo; n < hi; n++) {
            uint64_t a;
            if (rb) a = iroot(ipow(n, ra), rb);
            else {
                long double v = powl((long double)n, cl), fr = v - floorl(v);
                if (fr < 1e-2L || fr > 1 - 1e-2L)   /* long double error reaches ~1e-4 at 1e14 (review): recompute in quad */ { a = (uint64_t)floorq(powq((__float128)n, cq)); ng++; }
                else a = (uint64_t)floorl(v);
            }
            double la = log((double)a), la2 = log((double)a + 2);
            double wp = 1 / la, wt = 2 * C2 / (la * la2), fp = 1, ft = 1;
            if (rb) {
                uint64_t m = (uint64_t)llroundl(powl((long double)n, 1.0L / rb));
                while (m > 1) {
                    int p = spf[m]; while (m % p == 0) m /= p;
                    fp *= (a % p) ? 1.0 / (1 - 1.0 / p) : 0.0;
                    double nu = (p == 2) ? 1 : 2;
                    ft *= ((a % p) && ((a + 2) % p)) ? 1.0 / (1 - nu / p) : 0.0;
                }
            }
            hp += wp; mp += wp * fp; ht += wt; mt += wt * ft;
            if (isprime(a)) { np++; if (isprime(a + 2)) nt++; }
        }
        double *o = out + (size_t)b * 7; o[0] = np; o[1] = hp; o[2] = mp; o[3] = nt; o[4] = ht; o[5] = mt; o[6] = ng;
    }
    for (int b = 0; b < nb; b++) { double *o = out + (size_t)b * 7;
        printf("%d %.0f %.6f %.6f %.0f %.6f %.6f %.0f\n", b, o[0], o[1], o[2], o[3], o[4], o[5], o[6]); }
    return 0;
}
