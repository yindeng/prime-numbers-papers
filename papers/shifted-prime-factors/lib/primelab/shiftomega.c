/* primelab shiftomega: law of Omega(p+2) and omega(p+2) over odd primes p in (x0, X], and the per-integer
   Hardy-Littlewood model. Moved from exp232 cnt232.c; logic unchanged. New (exp235): optional third argument x0
   (default 0 = cnt232's behaviour), and a base-prime table sized for sqrt(X) up to ~1e9.
   Segmented sieve over odd m = p+2 (own code; same method as lib/primelab/winsum.c).
   For each odd m >= 5 (p = m-2 >= 3), with h(m) = prod_{l | m} (l-1)/(l-2):
     model  MO[k] += 2 C2 h(m) / log(m-2)   (k = Omega(m)),  Mw[k] likewise with k = omega(m)
     base   BO[k] += 2 / log(m-2)            (random odd m, no local correction)
     data   PO[k] += [m-2 prime]             (only with mode "data")
   Contributions are binned by p = m-2 into bands (b_{i-1}, b_i] given on the command line.
   usage: shiftomega model|data b1,b2,... [x0]  > out    (bands ascending, all > x0; the last is X;
          contributions binned by p into (x0, b1], (b1, b2], ...)
   New (exp236): modes "model+lpf" / "data+lpf" print, after the usual table, the law of the largest prime factor:
     lines "L band bin M B P": u = log P+(m) / log(m-2) in bins [bin/NBIN, (bin+1)/NBIN) for bin < NBIN, and
     bin = NBIN for u >= 1 (m = p+2 itself prime), with the same weights as above (M model, B base, P data). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

#define KM 48
#define SEG (1ULL << 22)      /* odd numbers per segment */
#define MAXB 16
#define NBIN 1000             /* largest-prime-factor histogram (+lpf modes): bins of u, plus one for u >= 1 */
static const double C2 = 0.66016181584686957392781211;

int main(int argc, char **argv) {
    if (argc != 3 && argc != 4) { fprintf(stderr, "usage: shiftomega model|data b1,b2,... [x0]\n"); return 1; }
    uint64_t x0 = argc == 4 ? strtoull(argv[3], 0, 10) : 0;
    int data = strncmp(argv[1], "data", 4) == 0;
    int lpf = strstr(argv[1], "+lpf") != 0;
    if (strcmp(argv[1], "model") && strcmp(argv[1], "data") && strcmp(argv[1], "model+lpf") && strcmp(argv[1], "data+lpf")) {
        fprintf(stderr, "mode must be model, data, model+lpf or data+lpf\n"); return 1; }
    uint64_t B[MAXB]; int nb = 0;
    for (char *t = strtok(argv[2], ","); t && nb < MAXB; t = strtok(0, ",")) B[nb++] = strtoull(t, 0, 10);
    uint64_t X = B[nb - 1], mtop = X + 2;               /* odd m in [5, mtop] (mtop parity handled below) */
    uint64_t P = (uint64_t)sqrt((double)mtop) + 2;
    char *comp = calloc(P + 1, 1);
    size_t cap = (size_t)(1.3 * P / log((double)P > 3 ? (double)P : 3.0)) + 100;
    uint32_t *pr = malloc(sizeof(uint32_t) * cap); size_t np = 0;
    for (uint64_t i = 3; i <= P; i++) if (!comp[i] && (i & 1)) { pr[np++] = i; for (uint64_t j = i * i; j <= P; j += i) comp[j] = 1; }
    for (uint64_t i = 4; i <= P; i += 2) comp[i] = 1;
    free(comp);
    double *hf = malloc(sizeof(double) * np);
    for (size_t k = 0; k < np; k++) hf[k] = (pr[k] - 1.0) / (pr[k] - 2.0);
    /* accumulators [band][k] */
    static long double MO[MAXB][KM], Mw[MAXB][KM], BO[MAXB][KM], Bw[MAXB][KM];
    static uint64_t PO[MAXB][KM], Pw[MAXB][KM];
    static long double HM[MAXB][NBIN + 1], HB[MAXB][NBIN + 1];
    static uint64_t HP[MAXB][NBIN + 1];
    /* odd m = m0 + 2 j, j = 0 .. J-1, m0 = smallest odd m > x0 + 2 (x0 = 0: m0 = 3, p = 1, skipped below).
       Segment s covers j in [s*SEG, ...). */
    uint64_t m0 = (x0 + 3) | 1;
    if (mtop < m0) { fprintf(stderr, "empty range\n"); return 1; }
    uint64_t J = (mtop - m0) / 2 + 1;
    uint64_t nseg = (J + SEG - 1) / SEG;
    #pragma omp parallel for schedule(dynamic)
    for (uint64_t s = 0; s < nseg; s++) {
        /* sieve also the odd number just below the segment (for [m-2 prime]) */
        uint64_t j0 = s * SEG, L = (j0 + SEG <= J) ? SEG : J - j0;
        uint64_t mlo = m0 + 2 * j0;                       /* first m of segment */
        uint64_t base = (mlo >= 5) ? mlo - 2 : mlo;       /* sieve from m = base */
        uint64_t off = (mlo - base) / 2, LL = L + off;
        uint64_t *r = malloc(LL * 8); unsigned char *om = calloc(LL, 1), *dw = calloc(LL, 1);
        double *h = malloc(LL * 8);
        uint64_t *lpa = lpf ? calloc(LL, 8) : 0;        /* largest prime factor (+lpf modes only) */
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
                if (lpf) lpa[i] = p;                  /* primes come in increasing order */
            }
        }
        for (uint64_t i = 0; i < LL; i++) if (r[i] > 1) { om[i]++; dw[i]++; h[i] *= (r[i] - 1.0) / (r[i] - 2.0); if (lpf) lpa[i] = r[i]; }
        static __thread long double lMO[MAXB][KM], lMw[MAXB][KM], lBO[MAXB][KM], lBw[MAXB][KM];
        static __thread uint64_t lPO[MAXB][KM], lPw[MAXB][KM];
        memset(lMO, 0, sizeof lMO); memset(lMw, 0, sizeof lMw); memset(lBO, 0, sizeof lBO); memset(lBw, 0, sizeof lBw);
        memset(lPO, 0, sizeof lPO); memset(lPw, 0, sizeof lPw);
        static __thread long double lHM[MAXB][NBIN + 1], lHB[MAXB][NBIN + 1];
        static __thread uint64_t lHP[MAXB][NBIN + 1];
        if (lpf) { memset(lHM, 0, sizeof lHM); memset(lHB, 0, sizeof lHB); memset(lHP, 0, sizeof lHP); }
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
            int isp = 0;
            if (data) {
                uint64_t ip = i - 1;  /* index of m-2 */
                if (om[ip] == 1) { lPO[b][ko]++; lPw[b][kd]++; isp = 1; }
            }
            if (lpf) {
                int bin;
                if (lpa[i] == m) bin = NBIN;
                else { double u = log((double)lpa[i]) / lp; bin = (int)(u * NBIN); if (bin >= NBIN) bin = NBIN - 1; if (bin < 0) bin = 0; }
                lHM[b][bin] += wm; lHB[b][bin] += wbase; if (isp) lHP[b][bin]++;
            }
        }
        #pragma omp critical
        for (int bb = 0; bb < nb; bb++) for (int k = 0; k < KM; k++) {
            MO[bb][k] += lMO[bb][k]; Mw[bb][k] += lMw[bb][k]; BO[bb][k] += lBO[bb][k]; Bw[bb][k] += lBw[bb][k];
            PO[bb][k] += lPO[bb][k]; Pw[bb][k] += lPw[bb][k];
        }
        if (lpf) {
            #pragma omp critical
            for (int bb = 0; bb < nb; bb++) for (int k = 0; k <= NBIN; k++) {
                HM[bb][k] += lHM[bb][k]; HB[bb][k] += lHB[bb][k]; HP[bb][k] += lHP[bb][k];
            }
        }
        free(r); free(om); free(dw); free(h); free(lpa);
    }
    printf("# shiftomega %s; x0 %llu; bands (upper p):", argv[1], (unsigned long long)x0);
    for (int bb = 0; bb < nb; bb++) printf(" %llu", (unsigned long long)B[bb]);
    printf("\n# columns: band k  M_Omega  M_omega  base_Omega  base_omega%s\n", data ? "  P_Omega  P_omega" : "");
    for (int bb = 0; bb < nb; bb++) for (int k = 0; k < KM; k++) {
        if (MO[bb][k] == 0 && Mw[bb][k] == 0 && BO[bb][k] == 0 && Bw[bb][k] == 0 && PO[bb][k] == 0 && Pw[bb][k] == 0) continue;
        printf("%llu %d %.6Lf %.6Lf %.6Lf %.6Lf", (unsigned long long)B[bb], k, MO[bb][k], Mw[bb][k], BO[bb][k], Bw[bb][k]);
        if (data) printf(" %llu %llu", (unsigned long long)PO[bb][k], (unsigned long long)Pw[bb][k]);
        printf("\n");
    }
    if (lpf) {
        printf("# largest prime factor: L band bin M B%s  (u = log P+(p+2)/log p in [bin/%d, (bin+1)/%d); bin %d: p+2 prime)\n",
               data ? " P" : "", NBIN, NBIN, NBIN);
        for (int bb = 0; bb < nb; bb++) for (int k = 0; k <= NBIN; k++) {
            if (HM[bb][k] == 0 && HB[bb][k] == 0 && HP[bb][k] == 0) continue;
            printf("L %llu %d %.6Lf %.6Lf", (unsigned long long)B[bb], k, HM[bb][k], HB[bb][k]);
            if (data) printf(" %llu", (unsigned long long)HP[bb][k]);
            printf("\n");
        }
    }
    return 0;
}
