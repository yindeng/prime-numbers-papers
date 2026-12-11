/* primelab shiftlaw: law of Omega(p+a), omega(p+a) and of the largest prime factor of p+a over odd primes p in
   (x0, X], any fixed shift a != 0, with the per-integer Hardy-Littlewood model. New in exp237; generalises
   shiftomega (a = 2), which it reproduces.
   For each odd n in (x0, X] with m = n + a >= 2 (n is the candidate p):
     HL weight  W(m) = S_a * prod_{l | m, l odd, l !| a} (l-1)/(l-2),  zero if some odd l | a divides m,
                S_a  = 2 C2 prod_{l odd | a} (l-1)/(l-2)    (Prob(n prime | factorisation of m) = W(m)/log n;
                the parity of m is forced: m odd if a even, m even if a odd)
     model  MO[k] += W(m)/log n  (k = Omega(m)),  Mw[k] likewise with omega(m)
     base   BO[k] += 2/log n     (random m of the right parity, no local correction)
     data   PO[k] += [n prime]
   With "+lpf": histogram of u = log P+(m)/log n in NBIN bins (bin NBIN: m itself prime), same three weights.
   usage: shiftlaw model|data|model+lpf|data+lpf a b1,b2,... [x0]   (bands ascending, contributions binned by p)
   Output format as shiftomega (table rows "band k MO Mw BO Bw [PO Pw]", then "L band bin M B [P]").
   New (exp240): modes "model+lpf+lam" / "data+lpf+lam" print, after the L lines, the same histogram weighted by the
   Liouville sign lambda(m) = (-1)^Omega(m): lines "Q band bin M B [P]" (P a signed integer). Other modes unchanged. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

#define KM 48
#define SEG (1ULL << 22)      /* odd n per segment */
#define MAXB 16
#define NBIN 1000
static const double C2 = 0.66016181584686957392781211;

/* factor the numbers v_j = vbase + 2 j (j < L, all of one parity) with the odd primes pr[0..np);
   outputs: om (Omega), dw (omega), h (prod over odd l | v, l !| a, of hf), zero (an odd l | a divides v), lp. */
static void factor_range(uint64_t vbase, uint64_t L, const uint32_t *pr, size_t np, const double *hf,
                         const unsigned char *divA, unsigned char *om, unsigned char *dw, double *h,
                         unsigned char *zero, uint64_t *lp, unsigned long long aa) {
    uint64_t *r = malloc(L * 8);
    for (uint64_t j = 0; j < L; j++) {
        uint64_t v = vbase + 2 * j; om[j] = 0; dw[j] = 0; h[j] = 1.0; zero[j] = 0; lp[j] = 1;
        if (v && !(v & 1)) { int t = __builtin_ctzll(v); v >>= t; om[j] = t; dw[j] = 1; lp[j] = 2; }
        r[j] = v;
    }
    uint64_t vend = vbase + 2 * (L - 1);
    for (size_t k = 0; k < np; k++) {
        uint64_t p = pr[k];
        if (p * p > vend) break;
        uint64_t v = (vbase + p - 1) / p * p; if ((v - vbase) & 1) v += p;
        for (; v <= vend; v += 2 * p) {
            uint64_t j = (v - vbase) / 2;
            do { r[j] /= p; om[j]++; } while (r[j] % p == 0);
            dw[j]++; lp[j] = p;
            if (divA[k]) zero[j] = 1; else h[j] *= hf[k];
        }
    }
    for (uint64_t j = 0; j < L; j++) if (r[j] > 1) {
        om[j]++; dw[j]++; lp[j] = r[j];
        /* the leftover prime can divide a (tiny windows, or a with a prime factor above the sieve bound) */
        if (aa && aa % r[j] == 0) zero[j] = 1; else h[j] *= (r[j] - 1.0) / (r[j] - 2.0);
    }
    free(r);
}

int main(int argc, char **argv) {
    if (argc != 4 && argc != 5) { fprintf(stderr, "usage: shiftlaw model|data|model+lpf|data+lpf|model+lpf+lam|data+lpf+lam a b1,b2,... [x0]\n"); return 1; }
    if (strcmp(argv[1], "model") && strcmp(argv[1], "data") && strcmp(argv[1], "model+lpf") && strcmp(argv[1], "data+lpf")
        && strcmp(argv[1], "model+lpf+lam") && strcmp(argv[1], "data+lpf+lam")) {
        fprintf(stderr, "bad mode\n"); return 1; }
    int data = strncmp(argv[1], "data", 4) == 0, lpf = strstr(argv[1], "+lpf") != 0, lam = strstr(argv[1], "+lam") != 0;
    long long a = strtoll(argv[2], 0, 10);
    if (a == 0) { fprintf(stderr, "a must be nonzero\n"); return 1; }
    uint64_t x0 = argc == 5 ? strtoull(argv[4], 0, 10) : 0;
    uint64_t B[MAXB]; int nb = 0;
    for (char *t = strtok(argv[3], ","); t && nb < MAXB; t = strtok(0, ",")) B[nb++] = strtoull(t, 0, 10);
    uint64_t X = B[nb - 1];
    uint64_t top = X + (a > 0 ? (uint64_t)a : 0) + 2;
    uint64_t P = (uint64_t)sqrt((double)top) + 2;
    char *comp = calloc(P + 1, 1);
    size_t cap = (size_t)(1.3 * P / log((double)P > 3 ? (double)P : 3.0)) + 100;
    uint32_t *pr = malloc(sizeof(uint32_t) * cap); size_t np = 0;
    for (uint64_t i = 3; i <= P; i++) if (!comp[i] && (i & 1)) { pr[np++] = i; for (uint64_t j = i * i; j <= P; j += i) comp[j] = 1; }
    free(comp);
    double *hf = malloc(sizeof(double) * np); unsigned char *divA = calloc(np, 1), *none = calloc(np, 1);
    unsigned long long aa = a > 0 ? a : -a;
    for (size_t k = 0; k < np; k++) {
        hf[k] = (pr[k] - 1.0) / (pr[k] - 2.0);
        if (aa % pr[k] == 0) divA[k] = 1;
    }
    /* singular series from the odd prime factors of |a| by trial division (they may exceed the sieve bound) */
    double Sa = 2.0 * C2;
    { unsigned long long t = aa; while (!(t & 1)) t >>= 1;
      for (unsigned long long q = 3; q * q <= t; q += 2) if (t % q == 0) { Sa *= (q - 1.0) / (q - 2.0); while (t % q == 0) t /= q; }
      if (t > 1) Sa *= (t - 1.0) / (t - 2.0); }
    static long double MO[MAXB][KM], Mw[MAXB][KM], BO[MAXB][KM], Bw[MAXB][KM];
    static uint64_t PO[MAXB][KM], Pw[MAXB][KM];
    static long double HM[MAXB][NBIN + 1], HB[MAXB][NBIN + 1];
    static uint64_t HP[MAXB][NBIN + 1];
    static long double QM[MAXB][NBIN + 1], QB[MAXB][NBIN + 1];   /* +lam: lambda(m)-weighted histograms */
    static int64_t QP[MAXB][NBIN + 1];
    /* odd n = n0 + 2 j: n0 = smallest odd n > x0 with n >= 3 and n + a >= 2 */
    uint64_t n0 = (x0 + 1) | 1; if (n0 < 3) n0 = 3;
    while ((long long)n0 + a < 2) n0 += 2;
    if (X < n0) { fprintf(stderr, "empty range\n"); return 1; }
    uint64_t J = (X - n0) / 2 + 1, nseg = (J + SEG - 1) / SEG;
    #pragma omp parallel for schedule(dynamic)
    for (uint64_t s = 0; s < nseg; s++) {
        uint64_t j0 = s * SEG, L = (j0 + SEG <= J) ? SEG : J - j0;
        uint64_t nlo = n0 + 2 * j0, mlo = (uint64_t)((long long)nlo + a);
        unsigned char *omn = malloc(L), *dwn = malloc(L), *zn = malloc(L), *om = malloc(L), *dw = malloc(L), *z = malloc(L);
        double *hn = malloc(L * 8), *h = malloc(L * 8); uint64_t *lpn = malloc(L * 8), *lp = malloc(L * 8);
        if (data) factor_range(nlo, L, pr, np, hf, none, omn, dwn, hn, zn, lpn, 0);     /* primality of n: Omega(n) == 1 */
        factor_range(mlo, L, pr, np, hf, divA, om, dw, h, z, lp, aa);
        static __thread long double lMO[MAXB][KM], lMw[MAXB][KM], lBO[MAXB][KM], lBw[MAXB][KM];
        static __thread uint64_t lPO[MAXB][KM], lPw[MAXB][KM];
        static __thread long double lHM[MAXB][NBIN + 1], lHB[MAXB][NBIN + 1];
        static __thread uint64_t lHP[MAXB][NBIN + 1];
        static __thread long double lQM[MAXB][NBIN + 1], lQB[MAXB][NBIN + 1];
        static __thread int64_t lQP[MAXB][NBIN + 1];
        if (lam) { memset(lQM, 0, sizeof lQM); memset(lQB, 0, sizeof lQB); memset(lQP, 0, sizeof lQP); }
        memset(lMO, 0, sizeof lMO); memset(lMw, 0, sizeof lMw); memset(lBO, 0, sizeof lBO); memset(lBw, 0, sizeof lBw);
        memset(lPO, 0, sizeof lPO); memset(lPw, 0, sizeof lPw);
        if (lpf) { memset(lHM, 0, sizeof lHM); memset(lHB, 0, sizeof lHB); memset(lHP, 0, sizeof lHP); }
        int b = 0;
        for (uint64_t j = 0; j < L; j++) {
            uint64_t n = nlo + 2 * j, m = mlo + 2 * j;
            while (b < nb && n > B[b]) b++;
            if (b >= nb) break;
            double ln = log((double)n);
            double wbase = 2.0 / ln, wm = z[j] ? 0.0 : Sa * h[j] / ln;
            int ko = om[j] < KM ? om[j] : KM - 1, kd = dw[j] < KM ? dw[j] : KM - 1;
            lMO[b][ko] += wm; lMw[b][kd] += wm; lBO[b][ko] += wbase; lBw[b][kd] += wbase;
            int isp = data && omn[j] == 1;
            if (isp) { lPO[b][ko]++; lPw[b][kd]++; }
            if (lpf) {
                int bin;
                if (lp[j] == m) bin = NBIN;
                else { double u = log((double)lp[j]) / ln; bin = (int)(u * NBIN); if (bin >= NBIN) bin = NBIN - 1; if (bin < 0) bin = 0; }
                lHM[b][bin] += wm; lHB[b][bin] += wbase; if (isp) lHP[b][bin]++;
                if (lam) {
                    int sg = (om[j] & 1) ? -1 : 1;
                    lQM[b][bin] += sg * wm; lQB[b][bin] += sg * wbase; if (isp) lQP[b][bin] += sg;
                }
            }
        }
        #pragma omp critical
        {
            for (int bb = 0; bb < nb; bb++) for (int k = 0; k < KM; k++) {
                MO[bb][k] += lMO[bb][k]; Mw[bb][k] += lMw[bb][k]; BO[bb][k] += lBO[bb][k]; Bw[bb][k] += lBw[bb][k];
                PO[bb][k] += lPO[bb][k]; Pw[bb][k] += lPw[bb][k];
            }
            if (lpf) for (int bb = 0; bb < nb; bb++) for (int k = 0; k <= NBIN; k++) {
                HM[bb][k] += lHM[bb][k]; HB[bb][k] += lHB[bb][k]; HP[bb][k] += lHP[bb][k];
            }
            if (lam) for (int bb = 0; bb < nb; bb++) for (int k = 0; k <= NBIN; k++) {
                QM[bb][k] += lQM[bb][k]; QB[bb][k] += lQB[bb][k]; QP[bb][k] += lQP[bb][k];
            }
        }
        free(omn); free(dwn); free(zn); free(om); free(dw); free(z); free(hn); free(h); free(lpn); free(lp);
    }
    printf("# shiftlaw %s; a %lld; x0 %llu; bands (upper p):", argv[1], a, (unsigned long long)x0);
    for (int bb = 0; bb < nb; bb++) printf(" %llu", (unsigned long long)B[bb]);
    printf("\n# columns: band k  M_Omega  M_omega  base_Omega  base_omega%s\n", data ? "  P_Omega  P_omega" : "");
    for (int bb = 0; bb < nb; bb++) for (int k = 0; k < KM; k++) {
        if (MO[bb][k] == 0 && Mw[bb][k] == 0 && BO[bb][k] == 0 && Bw[bb][k] == 0 && PO[bb][k] == 0 && Pw[bb][k] == 0) continue;
        printf("%llu %d %.6Lf %.6Lf %.6Lf %.6Lf", (unsigned long long)B[bb], k, MO[bb][k], Mw[bb][k], BO[bb][k], Bw[bb][k]);
        if (data) printf(" %llu %llu", (unsigned long long)PO[bb][k], (unsigned long long)Pw[bb][k]);
        printf("\n");
    }
    if (lpf) {
        printf("# largest prime factor: L band bin M B%s  (u = log P+(p+a)/log p in [bin/%d, (bin+1)/%d); bin %d: p+a prime)\n",
               data ? " P" : "", NBIN, NBIN, NBIN);
        for (int bb = 0; bb < nb; bb++) for (int k = 0; k <= NBIN; k++) {
            if (HM[bb][k] == 0 && HB[bb][k] == 0 && HP[bb][k] == 0) continue;
            printf("L %llu %d %.6Lf %.6Lf", (unsigned long long)B[bb], k, HM[bb][k], HB[bb][k]);
            if (data) printf(" %llu", (unsigned long long)HP[bb][k]);
            printf("\n");
        }
    }
    if (lam) {
        printf("# lambda-weighted largest prime factor: Q band bin M B%s  (weights times lambda(p+a) = (-1)^Omega(p+a))\n", data ? " P" : "");
        for (int bb = 0; bb < nb; bb++) for (int k = 0; k <= NBIN; k++) {
            if (HM[bb][k] == 0 && HB[bb][k] == 0 && HP[bb][k] == 0) continue;
            printf("Q %llu %d %.6Lf %.6Lf", (unsigned long long)B[bb], k, QM[bb][k], QB[bb][k]);
            if (data) printf(" %lld", (long long)QP[bb][k]);
            printf("\n");
        }
    }
    return 0;
}
