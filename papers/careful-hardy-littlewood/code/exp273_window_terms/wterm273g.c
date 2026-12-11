/* Exp 273: per-prime window terms, general p (including p | 2q).
   Near x0 = P/q, N = P(3 q^2 n - P^2), a_n = floor(N/(2q^3) + eps). For any prime p, with
   R' = N mod 2q^3 p:  a_n = (N - R')/(2q^3) + floor(R'/(2q^3) + eps), where (N - R')/(2q^3) is a
   multiple of p, so  a_n = V (mod p),  V = floor(R'/(2q^3)) + k',  k' = floor(f + eps), f = frac(R'/(2q^3)).
   With eps ~ 3u^2/(8 x0), the n-measure of the band k' is 2 sqrt(8 x0/3) (sqrt(k'+1-f) - sqrt(max(k'-f,0))).
   lambda_p = [p does not divide V]/(1 - 1/p). Averaging over P mod 2q^3 p (gcd(P, q) = 1) and n mod 2qp:
   W_{q,p} = nwin * 2 sqrt(8/3) * < sum_k' L_k'(f) (lambda_p - 1) >   (units of sqrt m per stretch).
   Usage: ./wterm273g q PMAX KMAX */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static long gcdl(long a, long b) { while (b) { long t = a % b; a = b; b = t; } return a < 0 ? -a : a; }
int main(int argc, char **argv) {
    int q = atoi(argv[1]), PMAX = atoi(argv[2]), KMAX = atoi(argv[3]);
    int nwin = 0; for (int j = 1; j <= q; j++) if (gcdl(j, q) == 1) nwin++; if (q == 2) nwin = 1;
    double tot = 0;
    for (int p = 2; p <= PMAX; p++) {
        int ip = 1; for (int d = 2; d * d <= p; d++) if (p % d == 0) ip = 0; if (!ip) continue;
        long Q = 2L * q * q * q, QP = Q * p; double acc = 0; long cnt = 0;
        for (long P = 0; P < QP; P++) {
            if (gcdl(P, q) != 1) continue;
            for (long nn = 0; nn < 2L * q * p; nn++) {
                long N = (P % QP) * ((3L * q * q * nn - P * P) % QP + QP) % QP; N %= QP;
                long base = N / Q; double f = (double)(N % Q) / Q; double s = 0;
                for (int k = 0; k < KMAX; k++) {
                    double L = sqrt(k + 1 - f) - sqrt(fmax(k - f, 0.0));
                    long V = base + k; double lam = (V % p) ? 1.0 / (1 - 1.0 / p) : 0.0;
                    s += L * (lam - 1);
                }
                acc += s; cnt++;
            }
        }
        double W = nwin * 2 * sqrt(8.0 / 3) * acc / cnt; tot += W;
        printf("q=%d p=%3d W=%+.5f cum=%+.5f\n", q, p, W, tot); fflush(stdout);
    }
    return 0;
}
