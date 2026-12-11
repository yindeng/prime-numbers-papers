/* Exp 281: does the gap repeat?  For each prime 100 < p <= X with next prime p + g, is n = p + 2g prime?
   Models for P(n prime), per prime:
     M0 naive:  S(2g)/ln n                              (pair singular series, g treated as an outside shift)
     M1 HL:     R(g)/ln n,  R(g) = S(0,g,2g)/S(0,g) = prod_l [l | g ? l/(l-1) : l(l-3)/((l-1)(l-2))]
     M2_z:      [n has no prime factor <= z] * prod_{l<=z} l/(l-1) / (e^gamma omega(u)) / ln n,  u = ln n / ln z
                (residues of the actual p; omega = Buchstab's function, the density of primes among z-rough numbers),
                z = 10, 100, 1000, 10000.
   Output per decade (10^k, 10^{k+1}]: counts, model sums, binomial variances; and over (1e8, X] the same split by
   g mod 6 and by g <= 120.  MODE 0 = design (no primality test of n = p + 2g).  Usage: ./gap281 X MODE */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#define SEG (1 << 24)
#define PAD 2048
#define ZMAX 10007
#define NZ 4
#define GMAX 1024
static const int Z[NZ] = {10, 100, 1000, 10000};
typedef struct { double n, obs, m0, m1, m2[NZ], v1, v2[NZ]; } Acc;   /* v2[k]: binomial variance under M2_z[k] */
static Acc dec[12], cls[3], byg[GMAX / 2 + 1], cal[12];   /* cal: M2_z applied to every odd n (calibration) */
static double omega_tab[4001];                    /* omega(u) for u = 1 + i/1000, i <= 4000 */
static double omega(double u) { if (u < 1) return 0; if (u >= 5) return 0.5614594835668851; double x = (u - 1) * 1000; int i = (int)x; double f = x - i; return omega_tab[i] * (1 - f) + omega_tab[i + 1] * f; }
static void add(Acc *a, double ob, double q0, double q1, const double *q2) {
    a->n += 1; a->obs += ob; a->m0 += q0; a->m1 += q1; for (int k = 0; k < NZ; k++) a->m2[k] += q2[k];
    a->v1 += q1 * (1 - q1); for (int k = 0; k < NZ; k++) a->v2[k] += q2[k] * (1 - q2[k]); }
int main(int argc, char **argv) {
    uint64_t X = strtoull(argv[1], 0, 10); int mode = atoi(argv[2]);
    /* Buchstab: (u w)' = w(u-1), w = 1/u on [1,2]; Euler steps of 1e-5 */
    { static double w[500001]; double h = 1e-5; int n = 500000; double uw;
      for (int i = 0; i <= 100000; i++) w[i] = 1.0 / (1 + i * h);
      uw = 2 * w[100000];
      for (int i = 100001; i <= n; i++) { double u = 1 + i * h; uw += h * 0.5 * (w[i - 1 - 100000] + w[i - 100000]); w[i] = uw / u; }
      for (int i = 0; i <= 4000; i++) omega_tab[i] = w[i * 100]; }
    uint64_t top = X + PAD + 64, R = (uint64_t)sqrtl((long double)top) + 1; if (R < ZMAX + 1) R = ZMAX + 1;
    char *bs = calloc(R + 1, 1); int nb = 0; uint32_t *base = malloc(sizeof(uint32_t) * (R + 1));
    for (uint64_t i = 2; i <= R; i++) if (!bs[i]) { base[nb++] = i; for (uint64_t j = i * i; j <= R; j += i) bs[j] = 1; }

    double theta[NZ], C2x2 = 2 * 0.6601618158468695739;
    for (int k = 0; k < NZ; k++) { theta[k] = 1; for (int i = 0; i < nb && base[i] <= (uint32_t)Z[k]; i++) theta[k] *= base[i] / (base[i] - 1.0);
                                   theta[k] /= exp(0.5772156649015329); }
    double Rg[GMAX + 1], S2[2 * GMAX + 1];
    for (int g = 2; g <= GMAX; g += 2) { double r = 1; for (int i = 0; i < nb && base[i] < 2000000; i++) { double l = base[i]; r *= (g % base[i] == 0) ? l / (l - 1) : l * (l - 3) / ((l - 1) * (l - 2)); } Rg[g] = r; }
    for (int h = 2; h <= 2 * GMAX; h += 2) { double s = C2x2; for (int i = 1; i < nb && base[i] <= (uint32_t)h; i++) if (h % base[i] == 0) s *= (base[i] - 1.0) / (base[i] - 2.0); S2[h] = s; }
    uint64_t nseg = (X + SEG - 1) / SEG;
    #pragma omp parallel
    {
        Acc *lcal = calloc(12, sizeof(Acc)), *ld = calloc(12, sizeof(Acc)), *lc = calloc(3, sizeof(Acc)), *lg = calloc(GMAX / 2 + 1, sizeof(Acc));
        uint16_t *tag = malloc(sizeof(uint16_t) * (SEG + PAD)); unsigned char *cmp = malloc(SEG + PAD);
        #pragma omp for schedule(dynamic, 1)
        for (uint64_t s = 0; s < nseg; s++) {
            uint64_t lo = s * SEG, hi = lo + SEG + PAD;                     /* [lo, hi) */
            memset(tag, 0, sizeof(uint16_t) * (SEG + PAD)); memset(cmp, 0, SEG + PAD);
            for (uint64_t i = lo; i < 2 && i < hi; i++) cmp[i - lo] = 1;
            for (int i = 0; i < nb; i++) { uint64_t q = base[i];
                if (q >= lo && q < hi && q <= ZMAX) tag[q - lo] = q;
                uint64_t st = q * q; if (st >= hi) break; if (st < lo) st = ((lo + q - 1) / q) * q;
                for (uint64_t j = st; j < hi; j += q) { cmp[j - lo] = 1; if (q <= ZMAX && !tag[j - lo]) tag[j - lo] = q; } }
            uint64_t a = lo < 101 ? 101 : lo, b = lo + SEG; if (b > X + 1) b = X + 1;
            for (uint64_t n = a | 1; n < b; n += 2) {   /* calibration: is M2_z right on average over all odd n? */
                double ln = log((double)n), q2[NZ], z0[1] = {0};
                for (int k = 0; k < NZ; k++) { int t = tag[n - lo]; q2[k] = (t == 0 || t > Z[k]) ? theta[k] / omega(ln / log((double)Z[k])) / ln : 0; }
                add(&lcal[(int)floor(log10((double)n - 0.5))], !cmp[n - lo], z0[0], z0[0], q2); }
            for (uint64_t p = a; p < b; p++) {
                if (cmp[p - lo]) continue;
                uint64_t pn = p + 1; while (cmp[pn - lo]) pn++;
                int g = (int)(pn - p); if (g > GMAX) { fprintf(stderr, "gap too large\n"); exit(1); }
                uint64_t n = p + 2 * (uint64_t)g; double ln = log((double)n);
                double ob = (mode == 1) ? !cmp[n - lo] : 0;
                double q0 = S2[2 * g] / ln, q1 = Rg[g] / ln, q2[NZ];
                for (int k = 0; k < NZ; k++) { int t = tag[n - lo]; int rough = (t == 0 || t > Z[k]);
                    q2[k] = rough ? theta[k] / omega(ln / log((double)Z[k])) / ln : 0; }
                int d = (int)floor(log10((double)p - 0.5));
                add(&ld[d], ob, q0, q1, q2);
                if (p > 100000000ULL) { add(&lc[(g / 2) % 3], ob, q0, q1, q2); add(&lg[g / 2], ob, q0, q1, q2); }
            }
        }
        #pragma omp critical
        { for (int i = 0; i < 12; i++) { double *d = (double *)&cal[i], *s = (double *)&lcal[i]; for (size_t j = 0; j < sizeof(Acc) / sizeof(double); j++) d[j] += s[j]; }
          for (int i = 0; i < 12; i++) { double *d = (double *)&dec[i], *s = (double *)&ld[i]; for (size_t j = 0; j < sizeof(Acc) / sizeof(double); j++) d[j] += s[j]; }
          for (int i = 0; i < 3; i++) { double *d = (double *)&cls[i], *s = (double *)&lc[i]; for (size_t j = 0; j < sizeof(Acc) / sizeof(double); j++) d[j] += s[j]; }
          for (int i = 0; i <= GMAX / 2; i++) { double *d = (double *)&byg[i], *s = (double *)&lg[i]; for (size_t j = 0; j < sizeof(Acc) / sizeof(double); j++) d[j] += s[j]; } }
        free(lcal); free(ld); free(lc); free(lg); free(tag); free(cmp);
    }
    printf("# X=%llu mode=%d omega(2)=%.6f omega(3)=%.6f theta=%.5f,%.5f,%.5f,%.5f\n", (unsigned long long)X, mode, omega(2), omega(3), theta[0], theta[1], theta[2], theta[3]);
    #define PR(lbl, A) printf("%s n=%.0f%s M0=%.2f M1=%.2f M2_10=%.2f M2_100=%.2f M2_1000=%.2f M2_10000=%.2f v1=%.2f v2_100=%.2f v2_1000=%.2f v2_10000=%.2f", lbl, (A).n, "", (A).m0, (A).m1, (A).m2[0], (A).m2[1], (A).m2[2], (A).m2[3], (A).v1, (A).v2[1], (A).v2[2], (A).v2[3]); \
                      if (mode == 1) printf(" obs=%.0f", (A).obs); printf("\n");
    char lb[64];
    for (int d = 2; d < 12; d++) if (dec[d].n) { sprintf(lb, "dec=1e%d", d); PR(lb, dec[d]); }
    for (int d = 2; d < 12; d++) if (cal[d].n) printf("calib dec=1e%d odd_n=%.0f primes=%.0f M2_10=%.2f M2_100=%.2f M2_1000=%.2f M2_10000=%.2f\n", d, cal[d].n, cal[d].obs, cal[d].m2[0], cal[d].m2[1], cal[d].m2[2], cal[d].m2[3]);
    for (int c = 0; c < 3; c++) { sprintf(lb, "gmod6=%d (p>1e8)", 2 * c); PR(lb, cls[c]); }
    for (int i = 1; i <= 60; i++) if (byg[i].n) { sprintf(lb, "g=%d (p>1e8)", 2 * i); PR(lb, byg[i]); }
    return 0;
}
