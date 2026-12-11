/* primelab/zmeas.c — moved unchanged from exp129_one_swap_identity/zmeas129.c (itself from exp126 zmeas126.c), exp138. */
/* Exp 129: the z-measure M_{z,conj z} (complex z) on partitions of n, distribution of lambda_1 (from exp126 zmeas126.c).
   M(lambda) = |(z)_lambda|^2 / (|z|^2)_n * dim(lambda)^2 / n!,   (z)_lambda = prod_{cells (i,j)} (z + j - i)  (j column, i row)
   usage: zmeas129 re im n   ->  prints "m  P(lambda_1 = m)" for m = 1..n, then the total mass (should be 1).
   Exp 202 (option, output above unchanged): zmeas re im n fm  -> additionally prints, for m = 0..n, lines
   "fm m E1 E2 E3" with Er = E[binom(N_m, r)], N_m = number of rows lambda_i > m (factorial moments of the count of
   large Thoma coordinates; Gorodetsky-Rodgers A.5: P(lambda_1 <= m) = 1 - E1 + E2 - E3 + ...). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

static int n, lam[256], len;
static double zr, zi, logconst, *P;
static int want_fm = 0;
static double *D1, *D2, *D3;   /* difference arrays over m: N_m = j on [lam_{j+1}, lam_j) */

static void visit(void) {
    int conj[256] = {0};
    for (int i = 0; i < len; i++) for (int j = 0; j < lam[i]; j++) conj[j]++;
    double lw = 0;
    for (int i = 0; i < len; i++)
        for (int j = 0; j < lam[i]; j++) {
            double cr = zr + j - i, c2 = cr * cr + zi * zi;
            if (c2 == 0) return;                      /* weight 0 (integer z) */
            int hook = lam[i] - j + conj[j] - i - 1;
            lw += log(c2) - 2 * log((double)hook);
        }
    double w = exp(lw + logconst);
    P[lam[0]] += w;
    if (want_fm)
        for (int j = 1; j <= len; j++) {           /* N_m = j for lam[j] <= m < lam[j-1]  (lam[len] = 0) */
            int a = (j < len) ? lam[j] : 0, b = lam[j - 1];
            double c1 = w * j, c2 = w * j * (j - 1) / 2.0, c3 = w * j * (j - 1) * (j - 2) / 6.0;
            D1[a] += c1; D1[b] -= c1; D2[a] += c2; D2[b] -= c2; D3[a] += c3; D3[b] -= c3;
        }
}

static void gen(int rem, int maxp) {
    if (rem == 0) { visit(); return; }
    for (int p = (rem < maxp ? rem : maxp); p >= 1; p--) {
        lam[len++] = p; gen(rem - p, p); len--;
    }
}

int main(int argc, char **argv) {
    zr = atof(argv[1]); zi = atof(argv[2]); n = atoi(argv[3]);
    P = calloc(n + 1, sizeof(double));
    want_fm = (argc > 4 && argv[4][0] == 'f');
    D1 = calloc(n + 2, sizeof(double)); D2 = calloc(n + 2, sizeof(double)); D3 = calloc(n + 2, sizeof(double));
    /* dim^2/n! = n!/prod hook^2 ; (z^2)_n = Gamma(z^2+n)/Gamma(z^2) */
    double a2 = zr * zr + zi * zi;
    logconst = lgamma(n + 1.0) - (lgamma(a2 + n) - lgamma(a2));
    gen(n, n);
    double tot = 0;
    for (int m = 1; m <= n; m++) { printf("%d %.15e\n", m, P[m]); tot += P[m]; }
    printf("total %.15e\n", tot);
    if (want_fm) {
        double e1 = 0, e2 = 0, e3 = 0;
        for (int m = 0; m <= n; m++) { e1 += D1[m]; e2 += D2[m]; e3 += D3[m]; printf("fm %d %.15e %.15e %.15e\n", m, e1, e2, e3); }
    }
    return 0;
}
