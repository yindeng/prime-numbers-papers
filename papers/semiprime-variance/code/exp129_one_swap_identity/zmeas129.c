/* Exp 129: the z-measure M_{z,conj z} (complex z) on partitions of n, distribution of lambda_1 (from exp126 zmeas126.c).
   M(lambda) = |(z)_lambda|^2 / (|z|^2)_n * dim(lambda)^2 / n!,   (z)_lambda = prod_{cells (i,j)} (z + j - i)  (j column, i row)
   usage: zmeas129 re im n   ->  prints "m  P(lambda_1 = m)" for m = 1..n, then the total mass (should be 1). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

static int n, lam[256], len;
static double zr, zi, logconst, *P;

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
    P[lam[0]] += exp(lw + logconst);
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
    /* dim^2/n! = n!/prod hook^2 ; (z^2)_n = Gamma(z^2+n)/Gamma(z^2) */
    double a2 = zr * zr + zi * zi;
    logconst = lgamma(n + 1.0) - (lgamma(a2 + n) - lgamma(a2));
    gen(n, n);
    double tot = 0;
    for (int m = 1; m <= n; m++) { printf("%d %.15e\n", m, P[m]); tot += P[m]; }
    printf("total %.15e\n", tot);
    return 0;
}
