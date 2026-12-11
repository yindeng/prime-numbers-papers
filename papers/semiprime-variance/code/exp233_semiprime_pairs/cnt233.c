/* Exp 233: pair counts #{n in [x0, x0+N) : Omega(n) = 2 and Omega(n+h) = 2}, h = 1..HM, in NB contiguous blocks,
   plus the counts of Omega = 2 in each block (for n and for n + h ranges the totals are reported for h = 0 offsets).
   Segmented Omega sieve as cnt229.c (exp 229); each segment is sieved over [lo, lo + SEG + HM).
   usage: cnt233 x0 N  > out.txt   (lines: block b, then N2 count, then pair counts h = 1..HM) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>

#define HM 30
#define NB 20
#define SEG 4000000ULL

int main(int argc, char **argv) {
    uint64_t x0 = strtoull(argv[1], 0, 10), N = strtoull(argv[2], 0, 10);
    uint64_t top = x0 + N + HM, P = (uint64_t)sqrt((double)top) + 2;
    char *comp = calloc(P + 1, 1); uint32_t *pr = malloc(4 * (P / 2 + 10)); size_t np = 0;
    for (uint64_t i = 2; i <= P; i++) if (!comp[i]) { pr[np++] = i; for (uint64_t j = i * i; j <= P; j += i) comp[j] = 1; }
    static uint64_t C[NB][HM + 1];
    uint64_t nseg = (N + SEG - 1) / SEG, blk = N / NB;
    #pragma omp parallel for schedule(dynamic)
    for (uint64_t s = 0; s < nseg; s++) {
        uint64_t lo = x0 + s * SEG, L = (lo + SEG <= x0 + N) ? SEG : x0 + N - lo, LL = L + HM;
        uint64_t *r = malloc(LL * 8); unsigned char *om = calloc(LL, 1);
        for (uint64_t i = 0; i < LL; i++) r[i] = lo + i;
        for (size_t k = 0; k < np; k++) {
            uint64_t p = pr[k]; if (p * p > lo + LL) break;
            for (uint64_t m = (lo + p - 1) / p * p; m < lo + LL; m += p) { uint64_t i = m - lo; do { r[i] /= p; om[i]++; } while (r[i] % p == 0); }
        }
        for (uint64_t i = 0; i < LL; i++) if (r[i] > 1) om[i]++;
        uint64_t loc[NB][HM + 1] = {{0}};
        for (uint64_t i = 0; i < L; i++) {
            if (om[i] != 2) continue;
            uint64_t b = (lo + i - x0) / blk; if (b >= NB) b = NB - 1;
            loc[b][0]++;
            for (int h = 1; h <= HM; h++) if (om[i + h] == 2) loc[b][h]++;
        }
        #pragma omp critical
        for (int b = 0; b < NB; b++) for (int h = 0; h <= HM; h++) C[b][h] += loc[b][h];
        free(r); free(om);
    }
    for (int b = 0; b < NB; b++) { printf("%d", b); for (int h = 0; h <= HM; h++) printf(" %llu", (unsigned long long)C[b][h]); printf("\n"); }
    return 0;
}
