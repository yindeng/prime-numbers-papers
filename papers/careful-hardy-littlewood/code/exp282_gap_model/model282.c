/* Exp 282: HL's random model alone predicts the empty-gap correction for "p + 2g prime".
   No real primes are used: only which integers are z-rough (no prime factor <= z).  In the model every integer m
   is "prime" with probability q(m) = [m z-rough] * Theta_z / (e^gamma omega(u)) / ln m, u = ln m / ln z, independently
   (the normalisation of exp 281's M2, calibrated there on ordinary prime counts).  Averaging over all integers m in
   [x0, x0 + W), for each even g:
     A_g = sum q(m) q(m+g) prod_{0<j<g} (1 - q(m+j))          (m "prime", next "prime" at m+g)
     B_g = sum q(m) q(m+g) prod_{0<j<g} (1 - q(m+j)) q(m+2g)  (and m+2g "prime")
     C_g = sum q(m) q(m+g),  D_g = sum q(m) q(m+g) q(m+2g)    (ignoring the empty gap)
   delta(g) = (B_g/A_g)/(D_g/C_g) - 1 is the model's correction to "P(m+2g prime | m, m+g prime)" from the empty gap.
   Usage: ./model282 x0 W z   (prints g, A, B, C, D, delta and its standard error over chunks of 5e7 for g <= 300) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#define GMAX 600
#define PADM (2 * GMAX + 8)
static double omega_tab[4001];
static double omega(double u) { if (u < 1) return 0; if (u >= 5) return 0.5614594835668851; double x = (u - 1) * 1000; int i = (int)x; double f = x - i; return omega_tab[i] * (1 - f) + omega_tab[i + 1] * f; }
int main(int argc, char **argv) {
    uint64_t x0 = strtoull(argv[1], 0, 10), W = strtoull(argv[2], 0, 10); int z = atoi(argv[3]);
    { static double w[500001]; double h = 1e-5, uw; int n = 500000;           /* Buchstab, as in exp 281 */
      for (int i = 0; i <= 100000; i++) w[i] = 1.0 / (1 + i * h);
      uw = 2 * w[100000];
      for (int i = 100001; i <= n; i++) { double u = 1 + i * h; uw += h * 0.5 * (w[i - 1 - 100000] + w[i - 100000]); w[i] = uw / u; }
      for (int i = 0; i <= 4000; i++) omega_tab[i] = w[i * 100]; }
    char *c = calloc(z + 1, 1); int np = 0, *pr = malloc(sizeof(int) * (z + 1));
    for (int i = 2; i <= z; i++) if (!c[i]) { pr[np++] = i; for (int j = 2 * i; j <= z; j += i) c[j] = 1; }
    double theta = 1; for (int i = 0; i < np; i++) theta *= pr[i] / (pr[i] - 1.0); theta /= exp(0.5772156649015329);
    const uint64_t CH = 50000000; int nch = (int)((W + CH - 1) / CH);
    static double A[GMAX + 1], B[GMAX + 1], C[GMAX + 1], D[GMAX + 1], dl[64][GMAX + 1];
    unsigned char *rough = malloc(CH + PADM); double *q = malloc(sizeof(double) * (CH + PADM));
    for (int k = 0; k < nch; k++) {
        uint64_t lo = x0 + k * CH, len = (k == nch - 1) ? W - k * CH : CH, L = len + PADM;
        memset(rough, 1, L);
        for (int i = 0; i < np; i++) { uint64_t p = pr[i], st = ((lo + p - 1) / p) * p; for (uint64_t j = st; j < lo + L; j += p) rough[j - lo] = 0; }
        for (uint64_t i = 0; i < L; i++) { double ln = log((double)(lo + i)); q[i] = rough[i] ? theta / omega(ln / log((double)z)) / ln : 0; }
        double Ak[GMAX + 1] = {0}, Bk[GMAX + 1] = {0}, Ck[GMAX + 1] = {0}, Dk[GMAX + 1] = {0};
        #pragma omp parallel
        {
            double a[GMAX + 1] = {0}, b[GMAX + 1] = {0}, cc[GMAX + 1] = {0}, d[GMAX + 1] = {0};
            #pragma omp for schedule(static)
            for (uint64_t i = 0; i < len; i++) {
                double qm = q[i]; if (qm == 0) continue;
                double surv = 1;
                for (int g = 1; g <= GMAX; g++) {
                    double qg = q[i + g]; if (qg == 0) continue;
                    double t = qm * qg, q2 = q[i + 2 * g];
                    cc[g] += t; d[g] += t * q2;
                    if (surv > 1e-15) { a[g] += t * surv; b[g] += t * surv * q2; }
                    surv *= 1 - qg;
                }
            }
            #pragma omp critical
            for (int g = 0; g <= GMAX; g++) { Ak[g] += a[g]; Bk[g] += b[g]; Ck[g] += cc[g]; Dk[g] += d[g]; }
        }
        for (int g = 0; g <= GMAX; g++) { A[g] += Ak[g]; B[g] += Bk[g]; C[g] += Ck[g]; D[g] += Dk[g];
            dl[k][g] = (Ak[g] > 0 && Dk[g] > 0) ? (Bk[g] / Ak[g]) / (Dk[g] / Ck[g]) - 1 : 0; }
    }
    printf("# chunks=%d x0=%llu W=%llu z=%d theta=%.6f omega(u at x0)=%.6f\n", nch, (unsigned long long)x0, (unsigned long long)W, z, theta, omega(log((double)x0) / log((double)z)));
    for (int g = 2; g <= 300; g += 2) if (A[g] > 0)
    { double m = 0, v = 0; for (int k = 0; k < nch; k++) m += dl[k][g]; m /= nch; for (int k = 0; k < nch; k++) v += (dl[k][g] - m) * (dl[k][g] - m);
        double se = nch > 1 ? sqrt(v / (nch - 1) / nch) : 0;
        printf("g=%d A=%.6e B=%.6e C=%.6e D=%.6e delta=%+.6f se=%.6f\n", g, A[g], B[g], C[g], D[g], D[g] > 0 ? (B[g] / A[g]) / (D[g] / C[g]) - 1 : 0.0, se); }
    return 0;
}
