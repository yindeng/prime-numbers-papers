/* Exp 229: z^k coefficients of the finite-x one-swap line sum (adapted from lib/primelab/oneswap.c, exp 133's q133.c;
   the amplitude a_q(z) is computed exactly as there, unnormalised, at NZ dial points on a circle |z| = rho, and the
   coefficient of z^k is extracted by a discrete Fourier transform).
   usage: ext229 L Y Qmax beta < dials.txt
     dials.txt: NZ, then NZ lines "zr zi l0r l0i l1r l1i l2r l2i l3r l3i" (Selberg–Delange lambdas of z^Omega at z),
     the points z_j = rho exp(2 pi i j / NZ), j = 0..NZ-1, in order (the first line also fixes rho = |z_0|).
   A_q(z) = sum over valuations (k_p)_{p|q} of prod_p w_p(k_p) * m_z(x e^-T) [* (1 + (z-1) beta_q/(L-T)) if beta],
     w_p(e-1) = -(1-z/p)(z/p)^(e-1)/(p-1),  w_p(k) = (1-z/p)(z/p)^k (k >= e)   (oneswap.c, not normalised by m_z(x)).
   B_q(k) = (1/NZ) sum_j A_q(z_j) z_j^-k  = Fourier coefficient at a/q of the indicator of Omega(n) = k.
   Prints, for each checkpoint Q (c*Y and Qmax): Q  S_1 .. S_KMAX,  S_k(Q) = sum_{2<=q<=Q} |B_q(k)|^2 W_Y(q);
   first line: "m" m_1 .. m_KMAX (the extracted mean densities at x).
   The indicator's window variance / (Y * mean) is then V_k = 1 - m_k - S_k / m_k. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <complex.h>

#define EPS 1e-10
#define NC 12
#define MAXZ 64
#define KMAX 4
static const double CK[NC] = {0.25, 0.5, 1, 2, 3, 5, 7, 10, 14, 20, 28, 40};
static double L; static int NZ, USEBETA; static double complex ZS[MAXZ], LAMS[MAXZ][4];

static double complex mden(int iz, double Ly) {
    double complex s = 0, Z = ZS[iz]; double il = 1 / Ly, pk = 1;
    for (int k = 0; k < 4; k++, pk *= il) s += LAMS[iz][k] * (pk + (Z - 1 - k) * pk * il);
    return cexp((Z - 1) * log(Ly)) * s;
}

typedef struct { int n; double T[64]; double complex w[64]; double mx; } plist;

static double complex dfs(int iz, double complex beta, plist *P, int np, int i, double T, double complex w, double floor_) {
    if (i == np) return w * mden(iz, L - T) * (USEBETA ? 1 + (ZS[iz] - 1) * beta / (L - T) : 1);
    double complex s = 0;
    for (int j = 0; j < P[i].n; j++) {
        double complex w2 = w * P[i].w[j]; double T2 = T + P[i].T[j];
        if (L - T2 < 3) break;
        double rest = 1; for (int k = i + 1; k < np; k++) rest *= P[k].mx;
        if (cabs(w2) * rest < floor_) { if (j > 0) break; else continue; }
        s += dfs(iz, beta, P, np, i + 1, T2, w2, floor_);
    }
    return s;
}

int main(int argc, char **argv) {
    if (argc != 5) { fprintf(stderr, "usage: ext229 L Y Qmax beta < dials\n"); return 1; }
    L = atof(argv[1]); int64_t Y = atoll(argv[2]), Qmax = atoll(argv[3]); USEBETA = atoi(argv[4]);
    if (scanf("%d", &NZ) != 1 || NZ > MAXZ) return 2;
    for (int j = 0; j < NZ; j++) { double a, b, l[8];
        if (scanf("%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf", &a, &b, l, l + 1, l + 2, l + 3, l + 4, l + 5, l + 6, l + 7) != 10) return 3;
        ZS[j] = a + I * b; for (int k = 0; k < 4; k++) LAMS[j][k] = l[2 * k] + I * l[2 * k + 1]; }
    double complex IZK[MAXZ][KMAX + 1];
    for (int j = 0; j < NZ; j++) for (int k = 0; k <= KMAX; k++) IZK[j][k] = cpow(ZS[j], -k) / NZ;
    printf("m");
    for (int k = 1; k <= KMAX; k++) { double complex s = 0; for (int j = 0; j < NZ; j++) s += mden(j, L) * IZK[j][k]; printf(" %.12g", creal(s)); }
    printf("\n");
    uint32_t *spf = calloc(Qmax + 1, 4);
    for (int64_t i = 2; i <= Qmax; i++) if (!spf[i]) for (int64_t j = i; j <= Qmax; j += i) if (!spf[j]) spf[j] = i;
    int64_t Qc[NC + 1]; int nc = 0;
    for (int c = 0; c < NC; c++) if ((int64_t)(CK[c] * Y) < Qmax) Qc[nc++] = (int64_t)(CK[c] * Y);
    Qc[nc++] = Qmax;
    double bins[(NC + 1) * KMAX] = {0};
    #pragma omp parallel for schedule(dynamic, 4096) reduction(+:bins[:(NC+1)*KMAX])
    for (int64_t q = 2; q <= Qmax; q++) {
        int64_t pr[16]; int ex[16], np = 0, m = q; int64_t phi = 1;
        while (m > 1) { int64_t p = spf[m]; int e = 0; while (m % p == 0) { m /= p; e++; }
            pr[np] = p; ex[np] = e; np++; phi *= (p - 1); for (int k = 1; k < e; k++) phi *= p; }
        long double S = 0;
        for (int s = 0; s < (1 << np); s++) {
            int64_t d = q; int sg = 1;
            for (int k = 0; k < np; k++) if (s >> k & 1) { d /= pr[k]; sg = -sg; }
            long double F;
            if (d >= Y) F = Y; else { int64_t J = (Y - 1) / d; F = (long double)Y + 2.0L * ((long double)J * Y - (long double)d * J * (J + 1) / 2); }
            S += sg * (long double)d * F;
        }
        double W = (double)((long double)phi - S / Y);
        double complex B[KMAX + 1] = {0};
        for (int iz = 0; iz < NZ; iz++) {
            double complex Z = ZS[iz], beta = 0;
            plist P[16]; double top = 1;
            for (int k = 0; k < np; k++) {
                double p = pr[k]; double complex u = Z / p, c = 1 - u, pw = cpow(u, ex[k] - 1);
                beta += Z * log(p) / (p - Z);
                int n = 0; P[k].T[n] = (ex[k] - 1) * log(p); P[k].w[n] = -c * pw / (p - 1); n++;
                double complex w = c * pw * u; int kk = ex[k];
                double first = cabs(w);
                while (n < 64 && cabs(w) > 1e-13 * first) { P[k].T[n] = kk * log(p); P[k].w[n] = w; n++; w *= u; kk++; }
                P[k].n = n; P[k].mx = fmax(cabs(P[k].w[0]), first); top *= P[k].mx;
            }
            double complex a = dfs(iz, beta, P, np, 0, 0, 1, EPS * top);
            for (int k = 1; k <= KMAX; k++) B[k] += a * IZK[iz][k];
        }
        int b = 0; while (q > Qc[b]) b++;
        for (int k = 1; k <= KMAX; k++) bins[b * KMAX + k - 1] += creal(B[k] * conj(B[k])) * W;
    }
    double cum[KMAX] = {0};
    for (int b = 0; b < nc; b++) { printf("%lld", (long long)Qc[b]);
        for (int k = 0; k < KMAX; k++) { cum[k] += bins[b * KMAX + k]; printf(" %.12g", cum[k]); } printf("\n"); }
    return 0;
}
