/* Exp 231: large-q function-field variance of N_k = #{f in a short interval : f has k irreducible factors}
   (Rodgers arXiv:1609.02967 Thm 3.1, factorisation function a = 1_{cycles = k}):
     Var / (q^{h+1} E|a|^2) = 1 - sum_{lambda_1 >= n-h-1} |a_lambda|^2 / P(c = k),
     a_lambda(k) = [t^k] s_lambda(1^t) = [t^k] prod_{cells} (t + content) / hook,   P(c = k) = |s(n, k)| / n!.
   usage: ff231 n r0      prints  sum_{lambda_1 >= r0} a_lambda(k)^2 for k = 1..4, and the partition count.
   (r0 = n - h - 1;  r0 = 1 sums over all partitions: Parseval check against |s(n,k)|/n!.) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define K 5
static int n, lam[512], len; static long double acc[K]; static long long cnt;

static void eval(void) {
    int conj[512] = {0};
    for (int i = 0; i < len; i++) for (int j = 0; j < lam[i]; j++) conj[j]++;
    long double p[K] = {1, 0, 0, 0, 0};
    for (int i = 0; i < len; i++) for (int j = 0; j < lam[i]; j++) {
        int c = j - i, h = lam[i] - j - 1 + conj[j] - i - 1 + 1;
        long double a = (long double)c / h, b = 1.0L / h;   /* factor (t + c)/h = a + b t */
        for (int d = K - 1; d >= 0; d--) p[d] = p[d] * a + (d ? p[d - 1] * b : 0);
    }
    for (int d = 1; d < K; d++) acc[d] += p[d] * p[d];
    cnt++;
}

static void rec(int rem, int maxp) {           /* rows 2.. of lambda */
    if (rem == 0) { eval(); return; }
    for (int p = (rem < maxp ? rem : maxp); p >= 1; p--) { lam[len++] = p; rec(rem - p, p); len--; }
}

int main(int argc, char **argv) {
    n = atoi(argv[1]); int r0 = atoi(argv[2]);
    for (int r = n; r >= r0 && r >= 1; r--) { len = 0; lam[len++] = r; rec(n - r, r); }
    printf("%d %d %lld", n, r0, cnt);
    for (int d = 1; d < K; d++) printf(" %.18Lg", acc[d]);
    printf("\n");
    return 0;
}
