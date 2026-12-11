/* primelab winsum: moved unchanged from exp130 win130.c (exp133). Build: make -C lib (gives lib/primelab/winsum). */
/* Exp 130: window sums of z^Omega(n) for chosen window lengths, at one height.
   usage: win130 x0 N Y1,Y2,...  out_prefix
   Sieves Omega on [x0, x0+N) in segments of 1e6 (exact division, as exp125's win125.c) and writes, for each Y,
     out_prefix.Y<Y>.bin : complex double [N/Y][ND]   sum over the window of z_d^Omega(n), windows [x0 + kY, x0 + (k+1)Y)
   and out_prefix.tot.txt: N, then for each dial: sum z^Omega (re im), sum |z|^(2 Omega).
   Dials: 0.5, i, 0.5+0.5i. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <complex.h>

#define K 64
#define ND 3
#define SEG 1000000ULL
#define MAXY 16

int main(int argc, char **argv) {
    if (argc != 5) { fprintf(stderr, "usage: win130 x0 N Y1,Y2,... out_prefix\n"); return 1; }
    uint64_t x0 = strtoull(argv[1], 0, 10), N = strtoull(argv[2], 0, 10);
    uint64_t Ys[MAXY]; int nY = 0;
    for (char *t = strtok(argv[3], ","); t && nY < MAXY; t = strtok(0, ",")) Ys[nY++] = strtoull(t, 0, 10);
    const double complex Z[ND] = {0.5, I, 0.5 + 0.5 * I};
    double complex zp[ND][K]; double ap[ND][K];
    for (int d = 0; d < ND; d++) { zp[d][0] = 1; ap[d][0] = 1;
        for (int a = 1; a < K; a++) { zp[d][a] = zp[d][a - 1] * Z[d]; ap[d][a] = ap[d][a - 1] * creal(Z[d] * conj(Z[d])); } }
    uint64_t top = x0 + N, P = (uint64_t)sqrt((double)top) + 2;
    char *comp = calloc(P + 1, 1);
    uint32_t *pr = malloc(sizeof(uint32_t) * (P / 2 + 10)); size_t np = 0;
    for (uint64_t i = 2; i <= P; i++) if (!comp[i]) {
        pr[np++] = i; for (uint64_t j = i * i; j <= P; j += i) comp[j] = 1; }
    free(comp);
    double complex *W[MAXY]; uint64_t nw[MAXY];
    for (int y = 0; y < nY; y++) { nw[y] = N / Ys[y]; W[y] = calloc(nw[y] * ND, sizeof(double complex)); }
    double complex S1[ND] = {0}; double S2[ND] = {0};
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
        double complex s1[ND] = {0}; double s2[ND] = {0};
        for (uint64_t i = 0; i < L; i++) for (int d = 0; d < ND; d++) { s1[d] += zp[d][om[i]]; s2[d] += ap[d][om[i]]; }
        for (int y = 0; y < nY; y++) {
            uint64_t Y = Ys[y], w0 = (lo - x0) / Y, w1 = (lo + L - 1 - x0) / Y, nloc = w1 - w0 + 1;
            double complex *loc = calloc(nloc * ND, sizeof(double complex));
            for (uint64_t i = 0; i < L; i++) {
                uint64_t w = (lo + i - x0) / Y - w0;
                for (int d = 0; d < ND; d++) loc[w * ND + d] += zp[d][om[i]];
            }
            #pragma omp critical
            for (uint64_t w = 0; w < nloc; w++) if (w0 + w < nw[y]) for (int d = 0; d < ND; d++) W[y][(w0 + w) * ND + d] += loc[w * ND + d];
            free(loc);
        }
        #pragma omp critical
        for (int d = 0; d < ND; d++) { S1[d] += s1[d]; S2[d] += s2[d]; }
        free(r); free(om);
    }
    char fn[512];
    for (int y = 0; y < nY; y++) {
        snprintf(fn, sizeof fn, "%s.Y%llu.bin", argv[4], (unsigned long long)Ys[y]);
        FILE *f = fopen(fn, "wb"); fwrite(W[y], sizeof(double complex), nw[y] * ND, f); fclose(f);
    }
    snprintf(fn, sizeof fn, "%s.tot.txt", argv[4]);
    FILE *f = fopen(fn, "w"); fprintf(f, "%llu\n", (unsigned long long)N);
    for (int d = 0; d < ND; d++) fprintf(f, "%.17g %.17g %.17g\n", creal(S1[d]), cimag(S1[d]), S2[d]);
    fclose(f);
    return 0;
}
