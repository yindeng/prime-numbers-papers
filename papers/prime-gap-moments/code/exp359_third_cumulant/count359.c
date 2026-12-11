/* Exp 359: power sums of N(x) = #{primes in (x, x+H]} over window starts x = X + j*s, x < X+R,
   for several H (stride s = max(1, H/10)), split into NB contiguous x-blocks.
   Segmented odd-only sieve of Eratosthenes, OpenMP over segments.
   Usage: count359 X R NB H1,H2,...   Output: "H block n S1 S2 S3 S4" lines (sums of N^k). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <omp.h>

#define SEG (1u << 22)
#define MAXH 16

typedef unsigned long long u64;

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: count359 X R NB H1,H2,...\n"); return 1; }
    u64 X = strtoull(argv[1], 0, 10), R = strtoull(argv[2], 0, 10); int NB = atoi(argv[3]);
    int Hs[MAXH], nH = 0, Hmax = 0;
    for (char *t = strtok(argv[4], ","); t && nH < MAXH; t = strtok(0, ",")) { Hs[nH] = atoi(t); if (Hs[nH] > Hmax) Hmax = Hs[nH]; nH++; }
    u64 top = X + R + Hmax + 2; u64 sq = (u64)sqrtl((long double)top) + 2;
    /* sieving primes */
    char *small = calloc(sq + 1, 1); int *ps = malloc(sizeof(int) * (sq / 2 + 10)); int np = 0;
    for (u64 i = 2; i <= sq; i++) if (!small[i]) { if (i > 2) ps[np++] = (int)i; for (u64 j = i * i; j <= sq; j += i) small[j] = 1; }
    size_t nacc = (size_t)nH * NB * 5;
    u64 *acc = calloc(nacc, sizeof(u64));
    u64 nseg = (R + SEG - 1) / SEG;
    #pragma omp parallel
    {
        u64 *lac = calloc(nacc, sizeof(u64));
        size_t span = SEG + Hmax + 2;             /* integers lo .. lo+span-1 */
        unsigned char *comp = malloc(span / 2 + 2);
        uint32_t *cnt = malloc(sizeof(uint32_t) * (span + 1));
        #pragma omp for schedule(dynamic, 1)
        for (u64 sgi = 0; sgi < nseg; sgi++) {
            u64 lo = X + sgi * SEG; if (lo % 2 == 0) lo--;   /* lo odd; comp[i] <-> lo + 2i */
            size_t nodd = span / 2 + 1;
            memset(comp, 0, nodd);
            for (int k = 0; k < np; k++) {
                u64 p = ps[k]; u64 st = ((lo + p - 1) / p) * p; if (st < p * p) st = p * p; if (st % 2 == 0) st += p;
                for (u64 v = st; v < lo + 2 * nodd; v += 2 * p) comp[(v - lo) / 2] = 1;
            }
            /* cnt[i] = #primes in [lo, lo+i) */
            cnt[0] = 0;
            for (size_t i = 0; i < span; i++) {
                u64 n = lo + i; int isp = (n & 1) && !comp[(n - lo) / 2];
                cnt[i + 1] = cnt[i] + isp;
            }
            u64 segA = X + sgi * SEG, segB = segA + SEG; if (segB > X + R) segB = X + R;
            for (int h = 0; h < nH; h++) {
                u64 H = Hs[h], s = H / 10 ? H / 10 : 1;
                u64 x = segA + (s - (segA - X) % s) % s;
                for (; x < segB; x += s) {
                    /* primes in (x, x+H] = cnt[x+H+1-lo] - cnt[x+1-lo] */
                    u64 N = cnt[x + H + 1 - lo] - cnt[x + 1 - lo];
                    int b = (int)((long double)(x - X) * NB / R);
                    u64 *a = lac + ((size_t)h * NB + b) * 5;
                    u64 N2 = N * N; a[0]++; a[1] += N; a[2] += N2; a[3] += N2 * N; a[4] += N2 * N2;
                }
            }
        }
        #pragma omp critical
        for (size_t i = 0; i < nacc; i++) acc[i] += lac[i];
        free(lac); free(comp); free(cnt);
    }
    for (int h = 0; h < nH; h++) for (int b = 0; b < NB; b++) {
        u64 *a = acc + ((size_t)h * NB + b) * 5;
        printf("%d %d %llu %llu %llu %llu %llu\n", Hs[h], b, a[0], a[1], a[2], a[3], a[4]);
    }
    return 0;
}
