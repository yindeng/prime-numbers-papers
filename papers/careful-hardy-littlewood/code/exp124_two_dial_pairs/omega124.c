/* Exp 124: joint histograms N_h(a,b) = #{n in sub-window : Omega(n)=a, Omega(n+h)=b}.
   usage: omega124 x0 B nsub out.bin
   out.bin: uint32 [nsub][NH][K][K], K = 48, shifts HS[] below.
   Each sub-window [lo, lo+S) is sieved on [lo, lo+S+HMAX) by exact division. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

#define K 48
#define NH 4
static const int HS[NH] = {1, 2, 6, 30};
#define HMAX 30

int main(int argc, char **argv) {
    if (argc != 5) { fprintf(stderr, "usage: omega124 x0 B nsub out.bin\n"); return 1; }
    uint64_t x0 = strtoull(argv[1], 0, 10), B = strtoull(argv[2], 0, 10);
    int nsub = atoi(argv[3]);
    uint64_t S = B / nsub, top = x0 + B + HMAX;
    uint64_t P = (uint64_t)sqrt((double)top) + 2;
    char *comp = calloc(P + 1, 1);
    uint32_t *pr = malloc(sizeof(uint32_t) * (P / 2 + 10)); size_t np = 0;
    for (uint64_t i = 2; i <= P; i++) if (!comp[i]) {
        pr[np++] = i; for (uint64_t j = i * i; j <= P; j += i) comp[j] = 1; }
    uint32_t *hist = calloc((size_t)nsub * NH * K * K, sizeof(uint32_t));
    #pragma omp parallel for schedule(dynamic)
    for (int s = 0; s < nsub; s++) {
        uint64_t lo = x0 + s * S, L = S + HMAX;
        uint64_t *r = malloc(L * 8); unsigned char *om = calloc(L, 1);
        for (uint64_t i = 0; i < L; i++) r[i] = lo + i;
        for (size_t k = 0; k < np; k++) {
            uint64_t p = pr[k];
            if (p * p > lo + L) break;
            uint64_t st = (lo + p - 1) / p * p;
            for (uint64_t m = st; m < lo + L; m += p) {
                uint64_t i = m - lo;
                do { r[i] /= p; om[i]++; } while (r[i] % p == 0);
            }
        }
        for (uint64_t i = 0; i < L; i++) if (r[i] > 1) om[i]++;
        uint32_t *H = hist + (size_t)s * NH * K * K;
        for (int t = 0; t < NH; t++)
            for (uint64_t i = 0; i < S; i++)
                H[(size_t)t * K * K + om[i] * K + om[i + HS[t]]]++;
        free(r); free(om);
    }
    FILE *f = fopen(argv[4], "wb");
    fwrite(hist, sizeof(uint32_t), (size_t)nsub * NH * K * K, f); fclose(f);
    return 0;
}
