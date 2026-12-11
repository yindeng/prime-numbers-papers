/* Exp 269 design (no primality tests): for c = a/b in {3/2, 4/3}, count n <= N
   with m = round(n^(1/b)) >= 2 dividing a_n = floor(n^(a/b)) (a_n > m), against
   the chance rate sum 1/m; convert the excess into the predicted deficit of
   primes D = (sum_forced w - sum_n w/m)/sum_n w, w = 1/ln a_n.
   Usage: ./design269 a b N */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef unsigned __int128 u128;
static u128 ipow(u128 x, int e) { u128 r = 1; while (e--) r *= x; return r; }
static uint64_t iroot(u128 v, int b) {          /* floor(v^(1/b)) */
    uint64_t x = (uint64_t)powl((long double)v, 1.0L / b);
    while (ipow((u128)x + 1, b) <= v) x++;
    while (ipow((u128)x, b) > v) x--;
    return x;
}
int main(int argc, char **argv) {
    int a = atoi(argv[1]), b = atoi(argv[2]); uint64_t N = strtoull(argv[3], 0, 10);
    double W = 0, Wf = 0, Wr = 0; uint64_t F = 0; double Er = 0;
    for (uint64_t n = 2; n <= N; n++) {
        uint64_t an = iroot(ipow(n, a), b);
        uint64_t m = (uint64_t)llroundl(powl((long double)n, 1.0L / b));
        double w = 1.0 / log((double)an);
        W += w;
        if (m >= 2) { Er += 1.0 / m; Wr += w / m; if (an % m == 0 && an > m) { F++; Wf += w; } }
    }
    printf("c=%d/%d N=%llu: forced m|a_n count=%llu, chance=%.0f, excess=%.0f (%.4f%% of n); "
           "sum w=%.1f; predicted deficit D=%.4f%%; Poisson rel se=%.4f%%\n",
           a, b, (unsigned long long)N, (unsigned long long)F, Er, F - Er, 100 * (F - Er) / N,
           W, 100 * (Wf - Wr) / W, 100 / sqrt(W));
    return 0;
}
