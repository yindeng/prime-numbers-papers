/* Exp 276: per-prime window terms W_{q,p} for a single prime p, q = 1..QMAX (q = 1 is the stretch centre),
   by the general rule of exp 273: near x0 = P/q, with N = P(3q^2 n - P^2) and R' = N mod 2q^3 p,
   a_n = floor(R'/(2q^3)) + k (mod p); band measure 2 sqrt(8/3)(sqrt(k+1-f) - sqrt(max(k-f,0))) per sqrt m.
   W_{q,p} = n_q * 2 sqrt(8/3) * < sum_k L_k (lambda_p - 1) >, lambda_p = [p does not divide V]/(1 - 1/p).
   K_p = sum_q W_{q,p}; predicted count excess #{n<=N: p | a_n} - N/p = -(1-1/p) (2/3) K_p N^{3/4}.
   Usage: ./kp276 p QMAX KMAX */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static long gcdl(long a, long b) { while (b) { long t = a % b; a = b; b = t; } return a < 0 ? -a : a; }
int main(int argc, char **argv) {
    int p = atoi(argv[1]), QMAX = atoi(argv[2]), KMAX = atoi(argv[3]); double K = 0;
    for (int q = 1; q <= QMAX; q++) {
        int nwin = 0; for (int j = 1; j <= q; j++) if (gcdl(j, q) == 1) nwin++; if (q == 2) nwin = 1;
        long Q = 2L * q * q * q, QP = Q * p; double acc = 0; long cnt = 0;
        #pragma omp parallel for reduction(+:acc,cnt) schedule(dynamic, 8)
        for (long P = 0; P < QP; P++) {
            if (gcdl(P, q) != 1) continue;
            for (long nn = 0; nn < 2L * q * p; nn++) {
                __int128 N = (__int128)P * (3L * q * q * nn - P * P);
                long R = (long)(((N % QP) + QP) % QP); long base = R / Q; double f = (double)(R % Q) / Q, s = 0;
                for (int k = 0; k < KMAX; k++) {
                    double L = sqrt(k + 1 - f) - sqrt(fmax(k - f, 0.0));
                    double lam = ((base + k) % p) ? 1.0 / (1 - 1.0 / p) : 0.0;
                    s += L * (lam - 1);
                }
                acc += s; cnt++;
            }
        }
        double W = nwin * 2 * sqrt(8.0 / 3) * acc / cnt; K += W;
        printf("p=%d q=%2d W=%+.5f K=%+.5f\n", p, q, W, K); fflush(stdout);
    }
    printf("p=%d K_p=%+.5f predicted C_p = -(1-1/p)(2/3)K_p = %+.5f\n", p, K, -(1 - 1.0 / p) * 2.0 / 3 * K);
    return 0;
}
