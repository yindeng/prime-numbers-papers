/* Exp 234 cross234: lib/primelab/zkext.c (exp229 ext229t.c) with the accumulation changed to the cross sums
   S_1k = sum_q [z^1]A_q [z^k]A_q W_Y(q), k = 1..4 (S_11 is zkext's S_1). Same input and output format.
   Origin note of zkext: Build: make -C lib (gives lib/primelab/zkext). Python: primelab.zkext. */
/* Exp 229: the same quantity as ext229.c, [z^k] of the one-swap amplitude A_q(z), k = 1..4, computed by truncated
   Taylor series in z instead of a DFT over dial points (exact up to rounding; no aliasing; much faster, because a
   valuation pattern of total degree sum k_p > 4 contributes nothing to z^1..z^4).
   usage: ext229t L Y Qmax beta < dials.txt   (same dial file as ext229: the lambdas' Taylor coefficients in z are
   obtained from it by a DFT on |z| = rho). Same output format as ext229.
   Series (degree <= 4 in z):
     m_z(y) = (1/Ly) exp(z l) sum_k lambda_k(z) [Ly^-k + (z-1-k) Ly^-(k+1)],  l = log Ly, Ly = log y,
     beta(z) = sum_{p|q} log p sum_{j>=1} (z/p)^j,  factor 1 + (z-1) beta(z)/Ly,
     w_p(e-1) = -(1 - z/p)(z/p)^(e-1)/(p-1),  w_p(k) = (1 - z/p)(z/p)^k, k = e..4.
   Valuation patterns with L - T < 3 are dropped (as oneswap.c); there is no relative-weight pruning. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <complex.h>
#include <string.h>

#define D 5          /* degrees 0..4 */
#define NC 12
static const double CK[NC] = {0.25, 0.5, 1, 2, 3, 5, 7, 10, 14, 20, 28, 40};
static double L, LAMT[4][D]; static int USEBETA;

static void mul(const double *a, const double *b, double *c) {
    double t[D] = {0};
    for (int i = 0; i < D; i++) if (a[i] != 0) for (int j = 0; i + j < D; j++) t[i + j] += a[i] * b[j];
    memcpy(c, t, sizeof t);
}

static void mser(double Ly, const double *beta, double *out) {   /* m_z(e^Ly) (1 + (z-1) beta/Ly) as a series */
    double l = log(Ly), e[D], s[D] = {0}, f = 1;
    for (int j = 0; j < D; j++) { e[j] = f / Ly; f *= l / (j + 1); }
    double pk = 1, il = 1 / Ly;
    for (int k = 0; k < 4; k++, pk *= il) {
        double br[D] = {0}; br[0] = pk + (-1 - k) * pk * il; br[1] = pk * il;   /* Ly^-k + (z-1-k) Ly^-(k+1) */
        double t[D]; mul(LAMT[k], br, t);
        for (int j = 0; j < D; j++) s[j] += t[j];
    }
    mul(e, s, out);
    if (USEBETA) { double fb[D] = {0}, zm[D] = {-1, 1, 0, 0, 0}, t[D]; mul(zm, beta, t);
        for (int j = 0; j < D; j++) fb[j] = t[j] / Ly; fb[0] += 1; mul(out, fb, out); }
}

typedef struct { int n; double T[D + 1]; double w[D + 1][D]; int deg[D + 1]; } plist;

static void dfs(plist *P, int np, int i, double T, const double *w, int deg, const double *beta, double *acc) {
    if (i == np) { double g[D], t[D]; mser(L - T, beta, g); mul(w, g, t); for (int j = 0; j < D; j++) acc[j] += t[j]; return; }
    for (int j = 0; j < P[i].n; j++) {
        int d2 = deg + P[i].deg[j]; if (d2 >= D) continue;
        double T2 = T + P[i].T[j]; if (L - T2 < 3) continue;
        double w2[D]; mul(w, P[i].w[j], w2);
        dfs(P, np, i + 1, T2, w2, d2, beta, acc);
    }
}

int main(int argc, char **argv) {
    if (argc != 5) { fprintf(stderr, "usage: ext229t L Y Qmax beta < dials\n"); return 1; }
    L = atof(argv[1]); int64_t Y = atoll(argv[2]), Qmax = atoll(argv[3]); USEBETA = atoi(argv[4]);
    int NZ; if (scanf("%d", &NZ) != 1) return 2;
    double complex zs[64], lam[64][4];
    for (int j = 0; j < NZ; j++) { double a, b, l[8];
        if (scanf("%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf", &a, &b, l, l + 1, l + 2, l + 3, l + 4, l + 5, l + 6, l + 7) != 10) return 3;
        zs[j] = a + I * b; for (int k = 0; k < 4; k++) lam[j][k] = l[2 * k] + I * l[2 * k + 1]; }
    for (int k = 0; k < 4; k++) for (int d = 0; d < D; d++) { double complex s = 0;
        for (int j = 0; j < NZ; j++) s += lam[j][k] * cpow(zs[j], -d); LAMT[k][d] = creal(s) / NZ; }
    double zero[D] = {0}, m0[D]; mser(L, zero, m0);
    printf("m"); for (int k = 1; k < D; k++) printf(" %.12g", m0[k]); printf("\n");
    uint32_t *spf = calloc(Qmax + 1, 4);
    for (int64_t i = 2; i <= Qmax; i++) if (!spf[i]) for (int64_t j = i; j <= Qmax; j += i) if (!spf[j]) spf[j] = i;
    int64_t Qc[NC + 1]; int nc = 0;
    for (int c = 0; c < NC; c++) if ((int64_t)(CK[c] * Y) < Qmax) Qc[nc++] = (int64_t)(CK[c] * Y);
    Qc[nc++] = Qmax;
    double bins[(NC + 1) * 4] = {0};
    #pragma omp parallel for schedule(dynamic, 4096) reduction(+:bins[:(NC+1)*4])
    for (int64_t q = 2; q <= Qmax; q++) {
        int64_t pr[16]; int ex[16], np = 0, m = q; int64_t phi = 1, deg0 = 0;
        while (m > 1) { int64_t p = spf[m]; int e = 0; while (m % p == 0) { m /= p; e++; }
            pr[np] = p; ex[np] = e; np++; phi *= (p - 1); for (int k = 1; k < e; k++) phi *= p; deg0 += e - 1; }
        int b = 0; while (q > Qc[b]) b++;
        if (deg0 >= D) continue;                       /* every pattern has degree >= sum (e_p - 1) */
        long double S = 0;
        for (int s = 0; s < (1 << np); s++) {
            int64_t d = q; int sg = 1;
            for (int k = 0; k < np; k++) if (s >> k & 1) { d /= pr[k]; sg = -sg; }
            long double F;
            if (d >= Y) F = Y; else { int64_t J = (Y - 1) / d; F = (long double)Y + 2.0L * ((long double)J * Y - (long double)d * J * (J + 1) / 2); }
            S += sg * (long double)d * F;
        }
        double W = (double)((long double)phi - S / Y);
        plist P[16]; double beta[D] = {0};
        for (int k = 0; k < np; k++) {
            double p = pr[k], lp = log(p), pj = 1;
            for (int j = 1; j < D; j++) { pj /= p; beta[j] += lp * pj; }
            int n = 0, e = ex[k];
            /* k_p = e-1: -(1 - z/p) z^(e-1) p^-(e-1) / (p-1) */
            for (int kk = e - 1; kk < D; kk++) {
                double c = pow(p, -kk) * (kk == e - 1 ? -1.0 / (p - 1) : 1.0);
                memset(P[k].w[n], 0, sizeof P[k].w[n]);
                P[k].w[n][kk] = c; if (kk + 1 < D) P[k].w[n][kk + 1] = -c / p;
                P[k].T[n] = kk * lp; P[k].deg[n] = kk; n++;
            }
            P[k].n = n;
        }
        double one[D] = {1, 0, 0, 0, 0}, a[D] = {0};
        dfs(P, np, 0, 0, one, 0, beta, a);
        for (int k = 1; k < D; k++) bins[b * 4 + k - 1] += a[1] * a[k] * W;
    }
    double cum[4] = {0};
    for (int b = 0; b < nc; b++) { printf("%lld", (long long)Qc[b]);
        for (int k = 0; k < 4; k++) { cum[k] += bins[b * 4 + k]; printf(" %.12g", cum[k]); } printf("\n"); }
    return 0;
}
