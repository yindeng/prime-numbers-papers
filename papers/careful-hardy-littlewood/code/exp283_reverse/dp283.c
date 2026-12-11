/* Exp 283: the a-priori "random-digit" singular series for N = p + rev(p).
   Digits of p: a_{D-1} = d1 (fixed), a_0 uniform in {1,3,7,9}, all other digits uniform in 0..9, independent.
   For each prime l <= 1000, by dynamic programming over the joint state (p mod M, N mod l), with
   N = sum_j a_j (10^j + 10^{D-1-j}) and M = 33 l (l <= LJ) or M = l (l > LJ):
   P_l = Prob(l | N | p coprime to M).  Conditioning jointly on 3 and 11 matters because both are digit-sum
   conditions (p mod 3 = digit sum, p mod 11 = alternating sum) and interact with l through 999 = 27*37, 1001 = 7*11*13.
   Prints P_l and F = prod_l (1 - P_l)/(1 - 1/l).  No primes or data are used.  Usage: ./dp283 D d1 [LJ=200] */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int main(int argc, char **argv) {
    int D = atoi(argv[1]), d1 = atoi(argv[2]), LJ = argc > 3 ? atoi(argv[3]) : 200; double F = 1;
    printf("# D=%d d1=%d\n", D, d1);
    for (int l = 2; l < 1000; l++) {
        int pr = 1; for (int t = 2; t * t <= l; t++) if (l % t == 0) pr = 0; if (!pr) continue;
        int M = (l != 3 && l != 11 && l <= LJ) ? 33 * l : l;
        int pw[32], pm[32]; pw[0] = 1 % l; pm[0] = 1 % M; for (int j = 1; j < 32; j++) { pw[j] = pw[j - 1] * 10 % l; pm[j] = pm[j - 1] * 10 % M; }
        double *cur = calloc((size_t)M * l, sizeof(double)), *nxt = calloc((size_t)M * l, sizeof(double));
        cur[0] = 1;
        for (int j = 0; j < D; j++) {
            int dg[10], nd = 0;
            if (j == D - 1) dg[nd++] = d1; else if (j == 0) { dg[0] = 1; dg[1] = 3; dg[2] = 7; dg[3] = 9; nd = 4; } else for (int a = 0; a < 10; a++) dg[nd++] = a;
            int wp = pm[j], wn = (pw[j] + pw[D - 1 - j]) % l;
            memset(nxt, 0, sizeof(double) * M * l);
            for (int x = 0; x < M; x++) for (int y = 0; y < l; y++) { double v = cur[x * l + y]; if (v == 0) continue;
                for (int k = 0; k < nd; k++) { int a = dg[k]; nxt[((x + a * wp) % M) * l + (y + a * wn) % l] += v / nd; } }
            double *t = cur; cur = nxt; nxt = t;
        }
        double pnz = 0, both = 0; for (int x = 0; x < M; x++) { if (x % l == 0 || (M != l && (x % 3 == 0 || x % 11 == 0))) continue;
            for (int y = 0; y < l; y++) pnz += cur[x * l + y]; both += cur[x * l + 0]; }
        double P = both / pnz; F *= (1 - P) / (1 - 1.0 / l);
        printf("l=%d P=%.8f ratio=%.5f joint=%d\n", l, P, P * l, M != l);
        free(cur); free(nxt);
    }
    printf("F=%.8f\n", F);
    return 0;
}
