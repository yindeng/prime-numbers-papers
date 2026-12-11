/* Exp 229: window counts of n with Omega(n) = k, k = 1..4 (segmented Omega sieve as lib/primelab/winsum.c, exp130 win130.c).
   usage: cnt229 x0 N Y1,Y2,... out_prefix
   writes out_prefix.Y<Y>.bin : uint32 [N/Y][4]  counts in windows [x0 + jY, x0 + (j+1)Y)
          out_prefix.tot.txt  : N, then the totals of Omega = 1..4 over [x0, x0+N). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

#define KM 4
#define SEG 4000000ULL
#define MAXY 16

int main(int argc, char **argv) {
    if (argc != 5) { fprintf(stderr, "usage: cnt229 x0 N Y1,Y2,... out_prefix\n"); return 1; }
    uint64_t x0 = strtoull(argv[1], 0, 10), N = strtoull(argv[2], 0, 10);
    uint64_t Ys[MAXY]; int nY = 0;
    for (char *t = strtok(argv[3], ","); t && nY < MAXY; t = strtok(0, ",")) Ys[nY++] = strtoull(t, 0, 10);
    uint64_t top = x0 + N, P = (uint64_t)sqrt((double)top) + 2;
    char *comp = calloc(P + 1, 1);
    uint32_t *pr = malloc(sizeof(uint32_t) * (P / 2 + 10)); size_t np = 0;
    for (uint64_t i = 2; i <= P; i++) if (!comp[i]) { pr[np++] = i; for (uint64_t j = i * i; j <= P; j += i) comp[j] = 1; }
    free(comp);
    uint32_t *W[MAXY]; uint64_t nw[MAXY];
    for (int y = 0; y < nY; y++) { nw[y] = N / Ys[y]; W[y] = calloc(nw[y] * KM, 4); }
    uint64_t T[KM] = {0};
    uint64_t nseg = (N + SEG - 1) / SEG;
    #pragma omp parallel for schedule(dynamic)
    for (uint64_t s = 0; s < nseg; s++) {
        uint64_t lo = x0 + s * SEG, L = (lo + SEG <= top) ? SEG : top - lo;
        uint64_t *r = malloc(L * 8); unsigned char *om = calloc(L, 1);
        for (uint64_t i = 0; i < L; i++) r[i] = lo + i;
        for (size_t k = 0; k < np; k++) {
            uint64_t p = pr[k];
            if (p * p > lo + L) break;
            for (uint64_t m = (lo + p - 1) / p * p; m < lo + L; m += p) {
                uint64_t i = m - lo;
                do { r[i] /= p; om[i]++; } while (r[i] % p == 0);
            }
        }
        for (uint64_t i = 0; i < L; i++) if (r[i] > 1) om[i]++;
        uint64_t t[KM] = {0};
        for (uint64_t i = 0; i < L; i++) if (om[i] >= 1 && om[i] <= KM) t[om[i] - 1]++;
        for (int y = 0; y < nY; y++) {
            uint64_t Y = Ys[y], w0 = (lo - x0) / Y, w1 = (lo + L - 1 - x0) / Y, nloc = w1 - w0 + 1;
            uint32_t *loc = calloc(nloc * KM, 4);
            for (uint64_t i = 0; i < L; i++) if (om[i] >= 1 && om[i] <= KM) loc[((lo + i - x0) / Y - w0) * KM + om[i] - 1]++;
            #pragma omp critical
            for (uint64_t w = 0; w < nloc; w++) if (w0 + w < nw[y]) for (int d = 0; d < KM; d++) W[y][(w0 + w) * KM + d] += loc[w * KM + d];
            free(loc);
        }
        #pragma omp critical
        for (int d = 0; d < KM; d++) T[d] += t[d];
        free(r); free(om);
    }
    char fn[512];
    for (int y = 0; y < nY; y++) {
        snprintf(fn, sizeof fn, "%s.Y%llu.bin", argv[4], (unsigned long long)Ys[y]);
        FILE *f = fopen(fn, "wb"); fwrite(W[y], 4, nw[y] * KM, f); fclose(f);
    }
    snprintf(fn, sizeof fn, "%s.tot.txt", argv[4]);
    FILE *f = fopen(fn, "w"); fprintf(f, "%llu\n", (unsigned long long)N);
    for (int d = 0; d < KM; d++) fprintf(f, "%llu\n", (unsigned long long)T[d]);
    fclose(f);
    return 0;
}
