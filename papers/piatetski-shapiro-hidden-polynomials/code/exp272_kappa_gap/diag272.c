/* Exp 272: per-stretch diagnostic of the exact-residue weight for a_n = floor(n^{3/2}).
   For m in [M0, M0+K): every n = m^2 + t, -m < t <= m. Class 0: t even; 1: t odd, m even;
   2: t odd, m odd. Leftover: r = a - m^3 - (3/2)tm (classes 0, 1), s = a - m^3 - 3((t-1)/2)m - (3m-1)/2 (class 2).
   Weight w = prod_{p | m or p <= 100} [p does not divide a]/(1 - 1/p).
   Output: "class r count sum_w" for r < RMAX, and r = RMAX for the rest; first line: sum sqrt(m).
   Usage: ./diag272 M0 K */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
#include <omp.h>
typedef unsigned __int128 u128;
#ifndef RMAX
#define RMAX 4000
#endif
static uint64_t icbrt_sq(uint64_t n) { /* floor(n^{3/2}) = isqrt(n^3) */
    u128 v = (u128)n * n * n; uint64_t x = (uint64_t)sqrtl((long double)v);
    while ((u128)(x + 1) * (x + 1) <= v) x++; while ((u128)x * x > v) x--; return x; }
int main(int argc, char **argv) {
    uint64_t M0 = strtoull(argv[1], 0, 10), K = strtoull(argv[2], 0, 10);
    int sp[30], ns = 0; for (int p = 2; p <= 100; p++) { int q = 1; for (int d = 2; d * d <= p; d++) if (p % d == 0) q = 0; if (q) sp[ns++] = p; }
    static double cnt[3][RMAX + 1], sw[3][RMAX + 1]; double sq = 0;
    for (uint64_t m = M0; m < M0 + K; m++) sq += sqrt((double)m);
    #pragma omp parallel
    {
        double (*lc)[RMAX + 1] = calloc(3, sizeof *lc), (*ls)[RMAX + 1] = calloc(3, sizeof *ls);
        #pragma omp for schedule(dynamic, 4)
        for (uint64_t m = M0; m < M0 + K; m++) {
            int P[64], np = 0; uint64_t v = m;
            for (uint64_t d = 2; d * d <= v; d++) if (v % d == 0) { P[np++] = (int)d; while (v % d == 0) v /= d; }
            if (v > 1) P[np++] = (int)v;
            for (int i = 0; i < ns; i++) { int dup = 0; for (int j = 0; j < np; j++) if (P[j] == sp[i]) dup = 1; if (!dup) P[np++] = sp[i]; }
            int64_t M = (int64_t)m;
            for (int64_t t = -M + 1; t <= M; t++) {
                uint64_t n = (uint64_t)(M * M + t);
                uint64_t a = icbrt_sq(n);
                int c; int64_t r;
                __int128 base = (__int128)M * M * M;
                if (!(t & 1)) { c = 0; r = (int64_t)((__int128)a - base - 3 * (t / 2) * M); }
                else if (!(M & 1)) { c = 1; r = (int64_t)((__int128)a - base - 3 * t * (M / 2)); }
                else { c = 2; r = (int64_t)((__int128)a - base - 3 * ((t - 1) / 2) * M - (3 * M - 1) / 2); }
                if (r < 0) { fprintf(stderr, "negative r at n=%llu\n", (unsigned long long)n); exit(1); }
                double w = 1; for (int j = 0; j < np; j++) { if (a % P[j] == 0) { w = 0; break; } w /= (1 - 1.0 / P[j]); }
                int b = r < RMAX ? (int)r : RMAX;
                lc[c][b] += 1; ls[c][b] += w;
            }
        }
        #pragma omp critical
        for (int c = 0; c < 3; c++) for (int b = 0; b <= RMAX; b++) { cnt[c][b] += lc[c][b]; sw[c][b] += ls[c][b]; }
        free(lc); free(ls);
    }
    printf("sumsqrt %.6f\n", sq);
    for (int c = 0; c < 3; c++) for (int b = 0; b <= RMAX; b++) if (cnt[c][b]) printf("%d %d %.0f %.6f\n", c, b, cnt[c][b], sw[c][b]);
    return 0;
}
