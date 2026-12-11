/* Exp 283 (post hoc diagnosis, after the failed P2): screen every prime 1000 < l < LMAX for digit locks.
   Random digits as in dp283.c (a_{D-1} = d1, a_0 in {1,3,7,9}, others 0..9), N = sum a_j (10^j + 10^{D-1-j});
   exact distribution of N mod l by DP over N mod l only (conditioning on l not dividing p ignored: O(1/l)).
   Prints l and ratio = l * P(l | N) when |ratio - 1| > 0.05, and the summed log-correction
   sum_l log((1 - P)/(1 - 1/l)) over (a) all screened primes and (b) those not in exp 283's measured list.
   Usage: ./screen283 D d1 LMAX */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static const int listed[31] = {1409,1933,2161,2531,2689,3541,4013,4093,4649,8779,9091,9901,21649,27961,52579,69857,333667,459691,513239,909091,1676321,2071723,2906161,5882353,10838689,99990001,121499449,265371653,1052788969,1056689261,1058313049};
int main(int argc, char **argv) {
    int D = atoi(argv[1]), d1 = atoi(argv[2]), LMAX = atoi(argv[3]);
    char *c = calloc(LMAX + 1, 1); for (int i = 2; (long)i * i <= LMAX; i++) if (!c[i]) for (int j = i * i; j <= LMAX; j += i) c[j] = 1;
    double *cur = malloc(sizeof(double) * LMAX), *nxt = malloc(sizeof(double) * LMAX), all = 0, unl = 0;
    for (int l = 1001; l <= LMAX; l++) { if (c[l]) continue;
        int pw[32]; pw[0] = 1; for (int j = 1; j < 32; j++) pw[j] = (int)((long)pw[j - 1] * 10 % l);
        memset(cur, 0, sizeof(double) * l); cur[0] = 1;
        for (int j = 0; j < D; j++) {
            int dg[10], nd = 0;
            if (j == D - 1) dg[nd++] = d1; else if (j == 0) { dg[0] = 1; dg[1] = 3; dg[2] = 7; dg[3] = 9; nd = 4; } else for (int a = 0; a < 10; a++) dg[nd++] = a;
            int w = (pw[j] + pw[D - 1 - j]) % l; memset(nxt, 0, sizeof(double) * l);
            for (int y = 0; y < l; y++) { double v = cur[y]; if (v == 0) continue; for (int k = 0; k < nd; k++) nxt[(int)((y + (long)dg[k] * w) % l)] += v / nd; }
            double *t = cur; cur = nxt; nxt = t; }
        double P = cur[0], ratio = P * l, lc = log((1 - P) / (1 - 1.0 / l)); all += lc;
        int isl = 0; for (int i = 0; i < 31; i++) if (listed[i] == l) isl = 1; if (!isl) unl += lc;
        if (fabs(ratio - 1) > 0.05) printf("l=%d ratio=%.3f %s\n", l, ratio, isl ? "listed" : "UNLISTED"); }
    printf("D=%d d1=%d LMAX=%d: correction from all screened primes %+.4f%%, from unlisted ones %+.4f%%\n", D, d1, LMAX, 100 * (exp(all) - 1), 100 * (exp(unl) - 1));
    return 0;
}
