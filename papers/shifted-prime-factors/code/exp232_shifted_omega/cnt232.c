/* Exp 232: law of Omega(p+2) and omega(p+2) over odd primes p <= X, and the per-integer
   Hardy-Littlewood model.
   Segmented sieve over odd m = p+2 (own code; same method as lib/primelab/winsum.c).
   For each odd m >= 5 (p = m-2 >= 3), with h(m) = prod_{l | m} (l-1)/(l-2):
     model  MO[k] += 2 C2 h(m) / log(m-2)   (k = Omega(m)),  Mw[k] likewise with k = omega(m)
     base   BO[k] += 2 / log(m-2)            (random odd m, no local correction)
     data   PO[k] += [m-2 prime]             (only with mode "data")
   Contributions are binned by p = m-2 into bands (b_{i-1}, b_i] given on the command line.
   usage: cnt232 model|data b1,b2,...  > out    (bands ascending; the last is X) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

#define KM 48
#define SEG (1ULL << 22)      /* odd numbers per segment */
#define MAXB 16
static const double C2 = 0.66016181584686957392781211;

int main(int argc, char **argv) {
    if (argc != 3) { fprintf(stderr, "usage: cnt232 model|data b1,b2,...\n"); return 1; }
    int data = strcmp(argv[1], "data") == 0;
    uint64_t B[MAXB]; int nb = 0;
    for (char *t = strtok(argv[2], ","); t && nb < MAXB; t = strtok(0, ",")) B[nb++] = strtoull(t, 0, 10);
    uint64_t X = B[nb - 1], mtop = X + 2;               /* odd m in [5, mtop] (mtop parity handled below) */
    uint64_t P = (uint64_t)sqrt((double)mtop) + 2;
    char *comp = calloc(P + 1, 1);
    uint32_t *pr = malloc(sizeof(uint32_t) * (P / 2 + 10)); size_t np = 0;
    for (uint64_t i = 3; i <= P; i++) if (!comp[i] && (i & 1)) { pr[np++] = i; for (uint64_t j = i * i; j <= P; j += i) comp[j] = 1; }
    for (uint64_t i = 4; i <= P; i += 2) comp[i] = 1;
    free(comp);
    double *hf = malloc(sizeof(double) * np);
    for (size_t k = 0; k < np; k++) hf[k] = (pr[k] - 1.0) / (pr[k] - 2.0);
    /* accumulators [band][k] */
    static long double MO[MAXB][KM], Mw[MAXB][KM], BO[MAXB][KM], Bw[MAXB][KM];
    static uint64_t PO[MAXB][KM], Pw[MAXB][KM];
    /* odd m = 3 + 2 j, j = 0 .. J-1 (m = 3 is p = 1: skipped). Segment s covers j in [s*SEG, ...). */
    uint64_t J = (mtop - 3) / 2 + 1;
    uint64_t nseg = (J + SEG - 1) / SEG;
    #pragma omp parallel for schedule(dynamic)
    for (uint64_t s = 0; s < nseg; s++) {
        /* sieve also the odd number just below the segment (for [m-2 prime]) */
        uint64_t j0 = s * SEG, L = (j0 + SEG <= J) ? SEG : J - j0;
        uint64_t mlo = 3 + 2 * j0;                       /* first m of segment */
        uint64_t base = (mlo >= 5) ? mlo - 2 : mlo;       /* sieve from m = base */
        uint64_t off = (mlo - base) / 2, LL = L + off;
        uint64_t *r = malloc(LL * 8); unsigned char *om = calloc(LL, 1), *dw = calloc(LL, 1);
        double *h = malloc(LL * 8);
        for (uint64_t i = 0; i < LL; i++) { r[i] = base + 2 * i; h[i] = 1.0; }
        uint64_t mend = base + 2 * (LL - 1);
        for (size_t k = 0; k < np; k++) {
            uint64_t p = pr[k];
            if (p * p > mend) break;
            uint64_t m = (base + p - 1) / p * p; if (!(m & 1)) m += p;
            for (; m <= mend; m += 2 * p) {
                uint64_t i = (m - base) / 2;
                do { r[i] /= p; om[i]++; } while (r[i] % p == 0);
                dw[i]++; h[i] *= hf[k];
            }
        }
        for (uint64_t i = 0; i < LL; i++) if (r[i] > 1) { om[i]++; dw[i]++; h[i] *= (r[i] - 1.0) / (r[i] - 2.0); }
        static __thread long double lMO[MAXB][KM], lMw[MAXB][KM], lBO[MAXB][KM], lBw[MAXB][KM];
        static __thread uint64_t lPO[MAXB][KM], lPw[MAXB][KM];
        memset(lMO, 0, sizeof lMO); memset(lMw, 0, sizeof lMw); memset(lBO, 0, sizeof lBO); memset(lBw, 0, sizeof lBw);
        memset(lPO, 0, sizeof lPO); memset(lPw, 0, sizeof lPw);
        int b = 0;
        for (uint64_t i = off; i < LL; i++) {
            uint64_t m = base + 2 * i, p = m - 2;
            if (m < 5) continue;
            while (b < nb && p > B[b]) b++;
            if (b >= nb) break;
            double lp = log((double)p);
            double wbase = 2.0 / lp, wm = 2.0 * C2 * h[i] / lp;
            int ko = om[i] < KM ? om[i] : KM - 1, kd = dw[i] < KM ? dw[i] : KM - 1;
            lMO[b][ko] += wm; lMw[b][kd] += wm; lBO[b][ko] += wbase; lBw[b][kd] += wbase;
            if (data) {
                uint64_t ip = i - 1;  /* index of m-2 */
                if (om[ip] == 1) { lPO[b][ko]++; lPw[b][kd]++; }
            }
        }
        #pragma omp critical
        for (int bb = 0; bb < nb; bb++) for (int k = 0; k < KM; k++) {
            MO[bb][k] += lMO[bb][k]; Mw[bb][k] += lMw[bb][k]; BO[bb][k] += lBO[bb][k]; Bw[bb][k] += lBw[bb][k];
            PO[bb][k] += lPO[bb][k]; Pw[bb][k] += lPw[bb][k];
        }
        free(r); free(om); free(dw); free(h);
    }
    printf("# cnt232 %s; bands (upper p):", argv[1]);
    for (int bb = 0; bb < nb; bb++) printf(" %llu", (unsigned long long)B[bb]);
    printf("\n# columns: band k  M_Omega  M_omega  base_Omega  base_omega%s\n", data ? "  P_Omega  P_omega" : "");
    for (int bb = 0; bb < nb; bb++) for (int k = 0; k < KM; k++) {
        if (MO[bb][k] == 0 && Mw[bb][k] == 0 && BO[bb][k] == 0 && Bw[bb][k] == 0 && PO[bb][k] == 0 && Pw[bb][k] == 0) continue;
        printf("%llu %d %.6Lf %.6Lf %.6Lf %.6Lf", (unsigned long long)B[bb], k, MO[bb][k], Mw[bb][k], BO[bb][k], Bw[bb][k]);
        if (data) printf(" %llu %llu", (unsigned long long)PO[bb][k], (unsigned long long)Pw[bb][k]);
        printf("\n");
    }
    return 0;
}
