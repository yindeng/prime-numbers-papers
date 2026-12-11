/* Exp 272: the measured excess sum (w - 1) and the theory excess sum (E(class, r) - 1),
   binned by x = t/m in NB bins over (-1, 1]. E is exp 271's class mean (A, g(p) = (p-1)^2/(p^2-p+1)).
   Per-stretch variant (diag272m): prints per m: m  D_q3  D_q2  D_rest  (each = sum_t (w - E)/sqrt m). Usage: ./diag272m M0 K */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <omp.h>
typedef unsigned __int128 u128;
static uint64_t isq3(uint64_t n) { u128 v = (u128)n * n * n; uint64_t x = (uint64_t)sqrtl((long double)v);
    while ((u128)(x + 1) * (x + 1) <= v) x++; while ((u128)x * x > v) x--; return x; }
#define LIM 2000000
static int spf[LIM];
static double gfac(long v, int skip2, int skip3) { double out = 1; if (v < 0) v = -v;
    while (v > 1) { int p = spf[v]; while (v % p == 0) v /= p;
        if ((p == 2 && skip2) || (p == 3 && skip3)) continue; out *= (double)(p - 1) * (p - 1) / ((double)p * p - p + 1); } return out; }
int main(int argc, char **argv) {
    uint64_t M0 = strtoull(argv[1], 0, 10), K = strtoull(argv[2], 0, 10); int NB = 1;
    for (int i = 2; i < LIM; i++) if (!spf[i]) for (int j = i; j < LIM; j += i) if (!spf[j]) spf[j] = i;
    double A = (M_PI * M_PI / 6) * 1.2020569031595942 / (pow(M_PI, 6) / 945);
    int sp[30], ns = 0; for (int p = 2; p <= 100; p++) if (spf[p] == p) sp[ns++] = p;
    double *out = calloc(3 * K, 8), sq = 0;
    for (uint64_t m = M0; m < M0 + K; m++) sq += sqrt((double)m);
    #pragma omp parallel
    {
        #pragma omp for schedule(dynamic, 4)
        for (uint64_t m = M0; m < M0 + K; m++) {
            int P[64], np = 0; uint64_t v = m;
            while (v > 1) { int p = spf[v]; P[np++] = p; while (v % p == 0) v /= p; }
            for (int i = 0; i < ns; i++) { int d = 0; for (int j = 0; j < np; j++) if (P[j] == sp[i]) d = 1; if (!d) P[np++] = sp[i]; }
            int64_t M = (int64_t)m; double d3 = 0, d2 = 0, dr = 0, W = 4 * sqrt((double)M);
            for (int64_t t = -M + 1; t <= M; t++) {
                uint64_t n = (uint64_t)(M * M + t), a = isq3(n);
                __int128 base = (__int128)M * M * M; long r; double E;
                if (!(t & 1)) { r = (long)((__int128)a - base - 3 * (t / 2) * M); E = r == 0 ? 0 : A / (7.0 / 6) * gfac(r, 0, 1); }
                else if (!(M & 1)) { r = (long)((__int128)a - base - 3 * t * (M / 2)); E = r == 0 ? 0 : A / 1.75 * gfac(r, 1, 1); }
                else { r = (long)((__int128)a - base - 3 * ((t - 1) / 2) * M - (3 * M - 1) / 2); E = A / 1.75 * gfac(2 * r - 1, 1, 1); }
                double w = 1; for (int j = 0; j < np; j++) { if (a % P[j] == 0) { w = 0; break; } w /= (1 - 1.0 / P[j]); }
                double x = w - E;
                if (fabs(fabs((double)t) - 2.0 * M / 3) < W) d3 += x; else if (fabs((double)t) > M - W) d2 += x; else dr += x;
            }
            double sm = sqrt((double)M); out[3 * (m - M0)] = d3 / sm; out[3 * (m - M0) + 1] = d2 / sm; out[3 * (m - M0) + 2] = dr / sm;
        }
    }
    for (uint64_t i = 0; i < K; i++) printf("%llu %.6f %.6f %.6f\n", (unsigned long long)(M0 + i), out[3 * i], out[3 * i + 1], out[3 * i + 2]);
    return 0;
}
