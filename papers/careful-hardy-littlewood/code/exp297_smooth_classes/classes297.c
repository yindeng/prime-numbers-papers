/* Exp 297: Riesz-weighted square-class sums.  For squarefree s <= YMAX and k >= 1 with v = s k^2 - c in [VMIN, xmax]:
   MODE 0 (c = 1): Omega(v) by trial division + Pollard-Brent; accumulates mu(s) w(s) [Omega(v) = a] (a = 1..20; slot 0 = all a)
   MODE 1 (c = h): primality of v (deterministic Miller-Rabin); accumulates mu(s) w(s) [v prime].
   Weights (columns): 0 sharp s<=100; 1,2: Y=1e3 r=1,2; 3,4: Y=1e4 r=1,2; 5,6: Y=1e5 r=1,2  with w = (1 - ln s/ln Y)^r;
   7: all s <= YMAX unweighted (exact identity check when YMAX >= max v + c).
   Contributions are cumulative over the checkpoints read from GRID (one x per line, ascending): a value counts at
   every checkpoint x_j >= v.  This is the exact class decomposition of sum lambda(v + c) (lambda = 1_squares * mu)
   truncated to s <= YMAX and weighted.  Uses no lambda values.
   Usage: ./classes297 YMAX c MODE VMIN GRID > out */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
typedef unsigned __int128 u128;
static inline uint64_t mulm(uint64_t a, uint64_t b, uint64_t m) { return (u128)a * b % m; }
static uint64_t powm(uint64_t a, uint64_t e, uint64_t m) { uint64_t r = 1; a %= m; while (e) { if (e & 1) r = mulm(r, a, m); a = mulm(a, a, m); e >>= 1; } return r; }
static int isprime(uint64_t n) {
    if (n < 2) return 0; static const uint64_t B[] = {2,3,5,7,11,13,17,19,23,29,31,37};
    for (int i = 0; i < 12; i++) { if (n == B[i]) return 1; if (n % B[i] == 0) return 0; }
    uint64_t d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) { uint64_t x = powm(B[i], d, n); if (x == 1 || x == n - 1) continue; int ok = 0;
        for (int r = 1; r < s; r++) { x = mulm(x, x, n); if (x == n - 1) { ok = 1; break; } } if (!ok) return 0; }
    return 1;
}
static uint64_t gcd64(uint64_t a, uint64_t b) { while (b) { uint64_t t = a % b; a = b; b = t; } return a; }
static uint64_t rho(uint64_t n) {            /* Pollard-Brent, returns a nontrivial factor of composite n */
    if (!(n & 1)) return 2;
    for (uint64_t cc = 1;; cc++) {
        uint64_t y = 2, x, g = 1, q = 1, ys = 0; uint64_t r = 1, m = 64;
        while (g == 1) { x = y; for (uint64_t i = 0; i < r; i++) y = (mulm(y, y, n) + cc) % n;
            uint64_t k = 0; while (k < r && g == 1) { ys = y; uint64_t lim = (m < r - k) ? m : r - k;
                for (uint64_t i = 0; i < lim; i++) { y = (mulm(y, y, n) + cc) % n; q = mulm(q, x > y ? x - y : y - x, n); }
                g = gcd64(q, n); k += m; } r <<= 1; }
        if (g == n) { do { ys = (mulm(ys, ys, n) + cc) % n; g = gcd64(x > ys ? x - ys : ys - x, n); } while (g == 1); }
        if (g != n) return g;
    }
}
static int Omega_big(uint64_t n) { if (n == 1) return 0; if (isprime(n)) return 1; uint64_t d = rho(n); return Omega_big(d) + Omega_big(n / d); }
static int SP[200]; static int nsp = 0;
static int Omega(uint64_t n) {
    int c = 0; for (int i = 0; i < nsp; i++) { uint64_t p = SP[i]; if (p * p > n) break; while (n % p == 0) { n /= p; c++; } }
    if (n > 1) c += Omega_big(n); return c;
}
#define NW 8
#define AM 21
int main(int argc, char **argv) {
    long Y = atol(argv[1]); long c = atol(argv[2]); int MODE = atoi(argv[3]); long VMIN = atol(argv[4]);
    double xs[512]; int nx = 0; FILE *f = fopen(argv[5], "r"); while (nx < 512 && fscanf(f, "%lf", &xs[nx]) == 1) nx++; fclose(f);
    for (int p = 2; nsp < 168; p++) { int ok = 1; for (int d = 2; d * d <= p; d++) if (p % d == 0) { ok = 0; break; } if (ok) SP[nsp++] = p; }
    signed char *mu = malloc(Y + 1); for (long i = 0; i <= Y; i++) mu[i] = 1; mu[0] = 0;
    { char *comp = calloc(Y + 1, 1); for (long p = 2; p <= Y; p++) if (!comp[p]) { for (long j = p; j <= Y; j += p) { comp[j] = (j != p); mu[j] = -mu[j]; } for (long j = p * p; j <= Y; j += p * p) mu[j] = 0; } free(comp); }
    double Ys[NW] = {100, 1e3, 1e3, 1e4, 1e4, 1e5, 1e5, 1e300}; int rs[NW] = {0, 1, 2, 1, 2, 1, 2, 0};
    int nth = omp_get_max_threads(); size_t per = (size_t)nx * NW * AM;
    double *acc = calloc((size_t)nth * per, sizeof(double));
    uint64_t xmax = (uint64_t)xs[nx - 1];
    #pragma omp parallel for schedule(dynamic, 16)
    for (long s = 1; s <= Y; s++) {
        if (!mu[s]) continue; double *A = acc + (size_t)omp_get_thread_num() * per; double w[NW];
        for (int t = 0; t < NW; t++) w[t] = (s > Ys[t]) ? 0 : (rs[t] == 0 ? 1.0 : pow(1.0 - log((double)s) / log(Ys[t]), rs[t]));
        int j = 0;
        for (uint64_t k = 1;; k++) {
            int64_t v = (int64_t)((uint64_t)s * k * k) - c; if (v > (int64_t)xmax) break; if (v < VMIN) continue;
            while ((double)v > xs[j]) j++;
            int a; if (MODE == 0) { a = Omega((uint64_t)v); if (a >= AM) a = AM - 1; } else a = isprime((uint64_t)v) ? 1 : -1;
            if (a < 0) continue;
            for (int t = 0; t < NW; t++) if (w[t] != 0) { A[((size_t)j * NW + t) * AM + 0] += mu[s] * w[t]; if (MODE == 0) A[((size_t)j * NW + t) * AM + a] += mu[s] * w[t]; }
        }
    }
    double *T = calloc(per, sizeof(double)); for (int th = 0; th < nth; th++) for (size_t i = 0; i < per; i++) T[i] += acc[(size_t)th * per + i];
    for (int jj = 1; jj < nx; jj++) for (int t = 0; t < NW; t++) for (int a = 0; a < AM; a++) T[((size_t)jj * NW + t) * AM + a] += T[((size_t)(jj - 1) * NW + t) * AM + a];
    printf("# classes297 YMAX=%ld c=%ld MODE=%d VMIN=%ld grid=%d; columns per checkpoint: weight t (0 sharp100; Y=1e3 r1,r2; 1e4 r1,r2; 1e5 r1,r2; 7 all s<=YMAX), slot 0 = all, a = 1..20\n", Y, c, MODE, VMIN, nx);
    for (int jj = 0; jj < nx; jj++) { printf("X %.0f", xs[jj]); for (int t = 0; t < NW; t++) for (int a = 0; a < (MODE == 0 ? AM : 1); a++) printf(" %.3f", T[((size_t)jj * NW + t) * AM + a]); printf("\n"); }
    return 0;
}
