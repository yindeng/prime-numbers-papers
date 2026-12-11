/* Exp 253: per-largest-element sums of Hardy-Littlewood singular series over even shifts.
   For even k <= KMAX:  T2[k] = Sg(0,k);  T3[k] = sum_{k1<k} Sg(0,k1,k);  T4[k] = sum_{k1<k2<k} Sg(0,k1,k2,k).
   Sg of an m-set D (m = |D|, containing 0):
     2^{m-1} * f3(nu_3) * Cm * prod_{l>=5, l in U} f_l(nu_l)/f_l(m),
     f_l(nu) = (1-nu/l)/(1-1/l)^m, Cm = prod_{l>=5} f_l(m) (passed in), U = primes >= 5 dividing some
     element or difference of D (for all other l >= 5, nu_l = m).
   Usage: sums253 KMAX C2' C3' C4' > out   (Cm' = prod_{l>=5} (1-m/l)/(1-1/l)^m)
   Output: "k T2 T3 T4" per even k, long double sums printed with 21 significant digits. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define MAXK 4096
static int nf[MAXK + 1], fac[MAXK + 1][6];   /* distinct primes >= 5 dividing n */

static void factor_tables(int kmax) {
    for (int n = 1; n <= kmax; n++) {
        int m = n; nf[n] = 0;
        for (int p = 2; p * p <= m; p++) if (m % p == 0) { if (p >= 5) fac[n][nf[n]++] = p; while (m % p == 0) m /= p; }
        if (m > 1 && m >= 5) fac[n][nf[n]++] = m;
    }
}

static double fl(int l, int nu, int m) { return (1.0 - (double)nu / l) / pow(1.0 - 1.0 / l, m); }

static int distinct(const int *r, int m) {
    int c = 0;
    for (int i = 0; i < m; i++) { int new = 1; for (int j = 0; j < i; j++) if (r[j] == r[i]) { new = 0; break; } c += new; }
    return c;
}

/* singular series of {0, d[0..m-2]} */
static double sg(const int *d, int m, double Cm) {
    int r[4]; r[0] = 0;
    for (int i = 0; i < m - 1; i++) r[i + 1] = d[i] % 3;
    int nu3 = distinct(r, m);
    if (nu3 >= 3 && m >= 3) { if (nu3 == 3) return 0.0; }
    double v = ldexp(1.0, m - 1) * fl(3, nu3, m) * Cm;
    if (v == 0.0) return 0.0;
    /* collect candidate primes */
    int U[64], nu_ = 0;
    int vals[6], nv = 0;
    for (int i = 0; i < m - 1; i++) vals[nv++] = d[i];
    for (int i = 0; i < m - 1; i++) for (int j = i + 1; j < m - 1; j++) vals[nv++] = abs(d[j] - d[i]);
    for (int a = 0; a < nv; a++) for (int b = 0; b < nf[vals[a]]; b++) {
        int p = fac[vals[a]][b], seen = 0;
        for (int c = 0; c < nu_; c++) if (U[c] == p) { seen = 1; break; }
        if (!seen) U[nu_++] = p;
    }
    for (int c = 0; c < nu_; c++) {
        int l = U[c]; r[0] = 0;
        for (int i = 0; i < m - 1; i++) r[i + 1] = d[i] % l;
        int nu = distinct(r, m);
        v *= fl(l, nu, m) / fl(l, m, m);
    }
    return v;
}

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: sums253 KMAX C2' C3' C4'\n"); return 1; }
    int kmax = atoi(argv[1]); double C2 = atof(argv[2]), C3 = atof(argv[3]), C4 = atof(argv[4]);
    if (kmax > MAXK) return 1;
    factor_tables(kmax);
    int nk = kmax / 2;
    long double *T2 = calloc(nk + 1, sizeof(long double)), *T3 = calloc(nk + 1, sizeof(long double)),
                *T4 = calloc(nk + 1, sizeof(long double));
    #pragma omp parallel for schedule(dynamic, 1)
    for (int c = nk; c >= 1; c--) {
        int k = 2 * c, d[3];
        d[0] = k; T2[c] = sg(d, 2, C2);
        long double s3 = 0, s4 = 0;
        for (int a = 1; a < c; a++) {
            int k1 = 2 * a;
            d[0] = k1; d[1] = k; s3 += sg(d, 3, C3);
            for (int b = a + 1; b < c; b++) { d[0] = k1; d[1] = 2 * b; d[2] = k; s4 += sg(d, 4, C4); }
        }
        T3[c] = s3; T4[c] = s4;
    }
    for (int c = 1; c <= nk; c++) printf("%d %.21Lg %.21Lg %.21Lg\n", 2 * c, T2[c], T3[c], T4[c]);
    return 0;
}
