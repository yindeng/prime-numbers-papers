/* Exp 126: the z-measure M_{z,z} on partitions of n, distribution of lambda_1.
   M(lambda) = (z)_lambda^2 / (z^2)_n * dim(lambda)^2 / n!,   (z)_lambda = prod_{cells (i,j)} (z + j - i)  (j column, i row)
   usage: zmeas126 z n   ->  prints "m  P(lambda_1 = m)" for m = 1..n, then the total mass (should be 1). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

static int n, lam[256], len;
static double z, logconst, *P;

static void visit(void) {
    int conj[256] = {0};
    for (int i = 0; i < len; i++) for (int j = 0; j < lam[i]; j++) conj[j]++;
    double lw = 0;
    for (int i = 0; i < len; i++)
        for (int j = 0; j < lam[i]; j++) {
            double c = z + j - i;
            if (c == 0) return;                       /* weight 0 (integer z) */
            int hook = lam[i] - j + conj[j] - i - 1;
            lw += 2 * log(fabs(c)) - 2 * log((double)hook);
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
    z = atof(argv[1]); n = atoi(argv[2]);
    P = calloc(n + 1, sizeof(double));
    /* dim^2/n! = n!/prod hook^2 ; (z^2)_n = Gamma(z^2+n)/Gamma(z^2) */
    logconst = lgamma(n + 1.0) - (lgamma(z * z + n) - lgamma(z * z));
    gen(n, n);
    double tot = 0;
    for (int m = 1; m <= n; m++) { printf("%d %.15e\n", m, P[m]); tot += P[m]; }
    printf("total %.15e\n", tot);
    return 0;
}
