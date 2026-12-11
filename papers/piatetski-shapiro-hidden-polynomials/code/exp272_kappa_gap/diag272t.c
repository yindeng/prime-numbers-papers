/* Exp 272: the measured excess sum (w - 1) and the theory excess sum (E(class, r) - 1),
   binned by x = t/m in NB bins over (-1, 1]. E is exp 271's class mean (A, g(p) = (p-1)^2/(p^2-p+1)).
   Usage: ./diag272t M0 K NB  -> lines "bin x_center meas theory count" ; first line sum sqrt m */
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
    uint64_t M0 = strtoull(argv[1], 0, 10), K = strtoull(argv[2], 0, 10); int NB = atoi(argv[3]);
    for (int i = 2; i < LIM; i++) if (!spf[i]) for (int j = i; j < LIM; j += i) if (!spf[j]) spf[j] = i;
    double A = (M_PI * M_PI / 6) * 1.2020569031595942 / (pow(M_PI, 6) / 945);
    int sp[30], ns = 0; for (int p = 2; p <= 100; p++) if (spf[p] == p) sp[ns++] = p;
    double *meas = calloc(NB, 8), *th = calloc(NB, 8), *cn = calloc(NB, 8), sq = 0;
    for (uint64_t m = M0; m < M0 + K; m++) sq += sqrt((double)m);
    #pragma omp parallel
    {
        double *lm = calloc(NB, 8), *lt = calloc(NB, 8), *lc = calloc(NB, 8);
        #pragma omp for schedule(dynamic, 4)
        for (uint64_t m = M0; m < M0 + K; m++) {
            int P[64], np = 0; uint64_t v = m;
            while (v > 1) { int p = spf[v]; P[np++] = p; while (v % p == 0) v /= p; }
            for (int i = 0; i < ns; i++) { int d = 0; for (int j = 0; j < np; j++) if (P[j] == sp[i]) d = 1; if (!d) P[np++] = sp[i]; }
            int64_t M = (int64_t)m;
            for (int64_t t = -M + 1; t <= M; t++) {
                uint64_t n = (uint64_t)(M * M + t), a = isq3(n);
                __int128 base = (__int128)M * M * M; long r; double E;
                if (!(t & 1)) { r = (long)((__int128)a - base - 3 * (t / 2) * M); E = r == 0 ? 0 : A / (7.0 / 6) * gfac(r, 0, 1); }
                else if (!(M & 1)) { r = (long)((__int128)a - base - 3 * t * (M / 2)); E = r == 0 ? 0 : A / 1.75 * gfac(r, 1, 1); }
                else { r = (long)((__int128)a - base - 3 * ((t - 1) / 2) * M - (3 * M - 1) / 2); E = A / 1.75 * gfac(2 * r - 1, 1, 1); }
                double w = 1; for (int j = 0; j < np; j++) { if (a % P[j] == 0) { w = 0; break; } w /= (1 - 1.0 / P[j]); }
                int b = (int)floor((double)(t + M) / (2.0 * M) * NB); if (b >= NB) b = NB - 1; if (b < 0) b = 0;
                lm[b] += w - 1; lt[b] += E - 1; lc[b] += 1;
            }
        }
        #pragma omp critical
        for (int b = 0; b < NB; b++) { meas[b] += lm[b]; th[b] += lt[b]; cn[b] += lc[b]; }
        free(lm); free(lt); free(lc);
    }
    printf("sumsqrt %.6f\n", sq);
    for (int b = 0; b < NB; b++) printf("%d %.6f %.6f %.6f %.0f\n", b, -1 + (b + 0.5) * 2.0 / NB, meas[b] / sq, th[b] / sq, cn[b]);
    return 0;
}
