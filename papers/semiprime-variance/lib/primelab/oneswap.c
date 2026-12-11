/* primelab oneswap: moved unchanged from exp133 q133.c (exp137). Build: make -C lib (gives lib/primelab/oneswap). Python: primelab.oneswap.line_sum. */
/* Exp 133: the finite-x one-swap line sum  S(Q) = sum_{2 <= q <= Q} |a_q|^2 W_Y(q)  (pred133.txt).
   usage: q133 L Y Qmax zr zi l0r l0i l1r l1i l2r l2i l3r l3i
     L = log x;  lambda_k = Selberg–Delange coefficients of z^Omega (sd133.py).
   a_q = sum over valuations (k_p)_{p|q} of prod_p w_p(k_p) * r(sum k_p log p),
     w_p(e-1) = -(1-z/p)(z/p)^(e-1)/(p-1),  w_p(k) = (1-z/p)(z/p)^k (k >= e),  r(T) = m(x e^-T)/m(x).
   Choices are pruned when their weight falls below EPS times the largest-weight choice, or when x e^-T < e^3.
   W_Y(q) = phi(q) - (1/Y) sum_{d|q} d mu(q/d) F(d),  F(d) = sum_{|h|<Y, d|h} (Y-|h|).
   Q133_BETA=1 (post hoc, not registered): each choice also gets the first-order coprimality factor
     1 + (z-1) beta_q / log(x/P),  beta_q = sum_{p|q} z log p/(p - z)  (from the Euler factors prod_{p|q} (1 - z p^-s)).
   Prints S(Q) at Q = c*Y for the checkpoints below (and Qmax). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <complex.h>

#define EPS 1e-10
#define NC 12
static const double CK[NC] = {0.25, 0.5, 1, 2, 3, 5, 7, 10, 14, 20, 28, 40};
static double L; static double complex Z, LAM[4], M0, BETA; static int USEBETA;
#pragma omp threadprivate(BETA)

static double complex mden(double Ly) {
    double complex s = 0; double il = 1 / Ly, pk = 1;   /* real powers Ly^-k; one complex exponential */
    for (int k = 0; k < 4; k++, pk *= il) s += LAM[k] * (pk + (Z - 1 - k) * pk * il);
    return cexp((Z - 1) * log(Ly)) * s;
}

typedef struct { int n; double T[64]; double complex w[64]; double mx; } plist;

static double complex dfs(plist *P, int np, int i, double T, double complex w, double floor_) {
    if (i == np) return w * mden(L - T) / M0 * (USEBETA ? 1 + (Z - 1) * BETA / (L - T) : 1);
    double complex s = 0;
    for (int j = 0; j < P[i].n; j++) {
        double complex w2 = w * P[i].w[j]; double T2 = T + P[i].T[j];
        if (L - T2 < 3) break;
        double rest = 1; for (int k = i + 1; k < np; k++) rest *= P[k].mx;
        if (cabs(w2) * rest < floor_) { if (j > 0) break; else continue; }
        s += dfs(P, np, i + 1, T2, w2, floor_);
    }
    return s;
}

int main(int argc, char **argv) {
    if (argc != 14) { fprintf(stderr, "usage\n"); return 1; }
    L = atof(argv[1]); int64_t Y = atoll(argv[2]), Qmax = atoll(argv[3]);
    Z = atof(argv[4]) + I * atof(argv[5]);
    for (int k = 0; k < 4; k++) LAM[k] = atof(argv[6 + 2 * k]) + I * atof(argv[7 + 2 * k]);
    M0 = mden(L);
    USEBETA = getenv("Q133_BETA") && atoi(getenv("Q133_BETA"));
    uint32_t *spf = calloc(Qmax + 1, 4);
    for (int64_t i = 2; i <= Qmax; i++) if (!spf[i]) for (int64_t j = i; j <= Qmax; j += i) if (!spf[j]) spf[j] = i;
    int64_t Qc[NC + 1]; int nc = 0;
    for (int c = 0; c < NC; c++) if ((int64_t)(CK[c] * Y) < Qmax) Qc[nc++] = (int64_t)(CK[c] * Y);
    Qc[nc++] = Qmax;
    double bins[NC + 1] = {0};
    #pragma omp parallel for schedule(dynamic, 4096) reduction(+:bins[:NC+1])
    for (int64_t q = 2; q <= Qmax; q++) {
        int64_t pr[16]; int ex[16], np = 0, m = q; int64_t phi = 1;
        while (m > 1) { int64_t p = spf[m]; int e = 0; while (m % p == 0) { m /= p; e++; }
            pr[np] = p; ex[np] = e; np++; phi *= (p - 1); for (int k = 1; k < e; k++) phi *= p; }
        /* W_Y(q) */
        long double S = 0;
        for (int s = 0; s < (1 << np); s++) {
            int64_t d = q; int sg = 1;
            for (int k = 0; k < np; k++) if (s >> k & 1) { d /= pr[k]; sg = -sg; }
            long double F;
            if (d >= Y) F = Y; else { int64_t J = (Y - 1) / d; F = (long double)Y + 2.0L * ((long double)J * Y - (long double)d * J * (J + 1) / 2); }
            S += sg * (long double)d * F;
        }
        double W = (double)((long double)phi - S / Y);
        /* a_q */
        plist P[16]; double top = 1; BETA = 0;
        for (int k = 0; k < np; k++) {
            double p = pr[k]; double complex u = Z / p, c = 1 - u, pw = cpow(u, ex[k] - 1);
            BETA += Z * log(p) / (p - Z);
            int n = 0; P[k].T[n] = (ex[k] - 1) * log(p); P[k].w[n] = -c * pw / (p - 1); n++;
            double complex w = c * pw * u; int kk = ex[k];
            double first = cabs(w);
            while (n < 64 && cabs(w) > 1e-13 * first) { P[k].T[n] = kk * log(p); P[k].w[n] = w; n++; w *= u; kk++; }
            P[k].n = n; P[k].mx = fmax(cabs(P[k].w[0]), first); top *= P[k].mx;
        }
        double complex a = dfs(P, np, 0, 0, 1, EPS * top);
        double v = creal(a * conj(a)) * W;
        int b = 0; while (q > Qc[b]) b++;
        bins[b] += v;
    }
    double cum = 0;
    for (int b = 0; b < nc; b++) { cum += bins[b]; printf("%lld %.12g\n", (long long)Qc[b], cum); }
    return 0;
}
