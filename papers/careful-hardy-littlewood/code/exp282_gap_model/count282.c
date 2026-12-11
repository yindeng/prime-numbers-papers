/* Exp 282: per (gap g, quarter-decade bin) sums of exp 281's M1 = R(g)/ln(p+2g) over primes A < p <= B, and (MODE 1)
   the count of p + 2g prime.  MODE 0 uses only p and its gap g (needed to know which g), never n = p + 2g.
   Bins: b = floor(4 (log10 p - 10)), i.e. (10^10, 10^10.25], ... for A = 1e10.
   Usage: ./count282 A B MODE   (prints "g= bin= np= M1= v1= obs=" rows) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#define SEG (1 << 24)
#define PAD 2048
#define GMAX 1024
#define NB 8
int main(int argc, char **argv) {
    uint64_t A = strtoull(argv[1], 0, 10), Bn = strtoull(argv[2], 0, 10); int mode = atoi(argv[3]);
    uint64_t top = Bn + PAD + 64, R = (uint64_t)sqrtl((long double)top) + 1;
    char *bs = calloc(R + 1, 1); int nb = 0; uint32_t *base = malloc(sizeof(uint32_t) * (R + 1));
    for (uint64_t i = 2; i <= R; i++) if (!bs[i]) { base[nb++] = i; for (uint64_t j = i * i; j <= R; j += i) bs[j] = 1; }
    static double Rg[GMAX + 1];   /* R(g) = S(0,g,2g)/S(0,g), as in exp 281 (primes < 2e6 in the product) */
    { char *c = calloc(2000001, 1); for (int i = 2; i * i <= 2000000; i++) if (!c[i]) for (int j = i * i; j <= 2000000; j += i) c[j] = 1;
      for (int g = 2; g <= GMAX; g += 2) { double r = 1; for (int l = 2; l < 2000000; l++) if (!c[l]) r *= (g % l == 0) ? l / (l - 1.0) : (double)l * (l - 3) / ((l - 1.0) * (l - 2.0)); Rg[g] = r; } free(c); }
    static double M1[GMAX + 1][NB], V1[GMAX + 1][NB], NP[GMAX + 1][NB], OB[GMAX + 1][NB];
    uint64_t s0 = A / SEG, s1 = Bn / SEG;
    #pragma omp parallel
    {
        double (*m1)[NB] = calloc(GMAX + 1, sizeof(double[NB])), (*v1)[NB] = calloc(GMAX + 1, sizeof(double[NB])),
               (*npp)[NB] = calloc(GMAX + 1, sizeof(double[NB])), (*ob)[NB] = calloc(GMAX + 1, sizeof(double[NB]));
        unsigned char *cmp = malloc(SEG + PAD);
        #pragma omp for schedule(dynamic, 1)
        for (uint64_t s = s0; s <= s1; s++) {
            uint64_t lo = s * SEG, hi = lo + SEG + PAD; memset(cmp, 0, SEG + PAD);
            for (uint64_t i = lo; i < 2 && i < hi; i++) cmp[i - lo] = 1;
            for (int i = 0; i < nb; i++) { uint64_t q = base[i], st = q * q; if (st >= hi) break; if (st < lo) st = ((lo + q - 1) / q) * q;
                for (uint64_t j = st; j < hi; j += q) cmp[j - lo] = 1; }
            uint64_t a = lo > A ? lo : A + 1, b = lo + SEG; if (b > Bn + 1) b = Bn + 1;
            for (uint64_t p = a; p < b; p++) {
                if (cmp[p - lo]) continue;
                uint64_t pn = p + 1; while (cmp[pn - lo]) pn++;
                int g = (int)(pn - p); if (g > GMAX) { fprintf(stderr, "gap\n"); exit(1); }
                double q1 = Rg[g] / log((double)(p + 2 * (uint64_t)g));
                int bin = (int)floor(4 * (log10((double)p) - log10((double)A))); if (bin < 0) bin = 0; if (bin >= NB) bin = NB - 1;
                m1[g][bin] += q1; v1[g][bin] += q1 * (1 - q1); npp[g][bin] += 1;
                if (mode == 1) ob[g][bin] += !cmp[p + 2 * g - lo];
            }
        }
        #pragma omp critical
        for (int g = 0; g <= GMAX; g++) for (int k = 0; k < NB; k++) { M1[g][k] += m1[g][k]; V1[g][k] += v1[g][k]; NP[g][k] += npp[g][k]; OB[g][k] += ob[g][k]; }
        free(m1); free(v1); free(npp); free(ob); free(cmp);
    }
    printf("# A=%llu B=%llu mode=%d\n", (unsigned long long)A, (unsigned long long)Bn, mode);
    for (int g = 2; g <= GMAX; g += 2) for (int k = 0; k < NB; k++) if (NP[g][k] > 0) {
        printf("g=%d bin=%d np=%.0f M1=%.4f v1=%.4f", g, k, NP[g][k], M1[g][k], V1[g][k]);
        if (mode == 1) printf(" obs=%.0f", OB[g][k]); printf("\n"); }
    return 0;
}
