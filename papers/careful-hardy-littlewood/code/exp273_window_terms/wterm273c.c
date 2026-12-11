/* Exp 273: exact W_q (C port of wterm273x.py, all primes): special primes {2,3} U primes(q) by the
   general rule a_n = floor((N mod 2q^3 S)/(2q^3)) + k (mod p), other odd primes by the numerator rule
   (closed-form Euler factors C * prod_{p | v} g(p)). Usage: ./wterm273c QMIN QMAX KMAX */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static long gcdl(long a, long b) { while (b) { long t = a % b; a = b; b = t; } return a < 0 ? -a : a; }
static int *spf;
int main(int argc, char **argv) {
    int QMIN = atoi(argv[1]), QMAX = atoi(argv[2]), KMAX = atoi(argv[3]);
    long LIM = 2L * QMAX * QMAX * QMAX * (KMAX + 2) + 10;
    spf = malloc(sizeof(int) * (LIM + 1));
    for (long i = 0; i <= LIM; i++) spf[i] = 0;
    for (long i = 2; i <= LIM; i++) if (!spf[i]) for (long j = i; j <= LIM; j += i) if (!spf[j]) spf[j] = (int)i;
    double A = (M_PI * M_PI / 6) * 1.2020569031595942 / (pow(M_PI, 6) / 945);
    for (int q = QMIN; q <= QMAX; q++) {
        int SP[8], ns = 0; SP[ns++] = 2; SP[ns++] = 3;
        for (int d = 5, x = q; d <= q; d++) if (x % d == 0 && spf[d] == d) { SP[ns++] = d; while (x % d == 0) x /= d; }
        long Q = 2L * q * q * q, MS = 1; for (int i = 0; i < ns; i++) MS *= SP[i];
        long MOD = Q * MS;
        double C = A; for (int i = 0; i < ns; i++) C /= 1 + 1.0 / (SP[i] * (SP[i] - 1.0));
        int nwin = 0; for (int j = 1; j <= q; j++) if (gcdl(j, q) == 1) nwin++; if (q == 2) nwin = 1;
        double acc = 0; long cnt = 0;
        #pragma omp parallel for reduction(+:acc,cnt) schedule(dynamic, 16)
        for (long P = 0; P < MOD; P++) {
            if (gcdl(P, q) != 1) continue;
            for (long nn = 0; nn < 2L * q * MS; nn++) {
                __int128 N = (__int128)P * (3L * q * q * nn - P * P);
                long RS = (long)(((N % MOD) + MOD) % MOD), R = RS % Q; double f = (double)R / Q, s = 0;
                for (int k = 0; k < KMAX; k++) {
                    double L = sqrt(k + 1 - f) - sqrt(fmax(k - f, 0.0));
                    long v = Q * k - R; if (v < 0) v = -v;
                    double w;
                    if (v == 0) w = 0; else { w = C; long x = v; while (x > 1) { int p = spf[x]; while (x % p == 0) x /= p;
                        int sp = 0; for (int i = 0; i < ns; i++) if (SP[i] == p) sp = 1; if (!sp) w *= (p - 1.0) * (p - 1) / ((double)p * p - p + 1); } }
                    long V = RS / Q + k;
                    for (int i = 0; i < ns && w > 0; i++) w *= (V % SP[i]) ? 1.0 / (1 - 1.0 / SP[i]) : 0.0;
                    s += L * (w - 1);
                }
                acc += s; cnt++;
            }
        }
        printf("q=%2d windows %2d  W_q = %+.5f\n", q, nwin, nwin * 2 * sqrt(8.0 / 3) * acc / cnt); fflush(stdout);
    }
    return 0;
}
