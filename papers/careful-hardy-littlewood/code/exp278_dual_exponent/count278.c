/* Exp 278: exact counts of p | a_n, a_n = floor(n^c), 2 <= n <= N, p in {2,3,5,7,11,13}.
   c = A/B (A, B > 0), or c = sqrt(2) when A = 0.  a_n by quad precision; for rational c, values within 1e-9
   of an integer are recomputed exactly with GMP (mpz_root of n^A); for sqrt(2) such values are only counted.
   Prints D_p/N^{c/2} and D_p/N^{1/2}, D_p = count - (N-1)/p, at each checkpoint.
   Usage: ./count278 A B N1 N2 ... (increasing).  OpenMP. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <quadmath.h>
#include <gmp.h>
static uint64_t exact_root(uint64_t n, int A, int B) { mpz_t x; mpz_init(x); mpz_ui_pow_ui(x, n, A); mpz_root(x, x, B); uint64_t r = mpz_get_ui(x); mpz_clear(x); return r; }
int main(int argc, char **argv) {
    int A = atoi(argv[1]), B = atoi(argv[2]); const int P[6] = {2,3,5,7,11,13};
    __float128 c = A ? (__float128)A / B : sqrtq(2.0Q); double cd = (double)c;
    long long cnt[6] = {0}, guard = 0; uint64_t lo = 2;
    for (int k = 3; k < argc; k++) {
        uint64_t hi = strtoull(argv[k], 0, 10); long long c0=0,c1=0,c2=0,c3=0,c4=0,c5=0,g=0;
        #pragma omp parallel for schedule(static, 1 << 16) reduction(+:c0,c1,c2,c3,c4,c5,g)
        for (uint64_t n = lo; n <= hi; n++) {
            __float128 v = powq((__float128)n, c), fr = v - floorq(v); uint64_t a = (uint64_t)floorq(v);
            if (fr < 1e-9Q || fr > 1 - 1e-9Q) { g++; if (A) a = exact_root(n, A, B); }
            c0 += a % 2 == 0; c1 += a % 3 == 0; c2 += a % 5 == 0; c3 += a % 7 == 0; c4 += a % 11 == 0; c5 += a % 13 == 0;
        }
        cnt[0]+=c0; cnt[1]+=c1; cnt[2]+=c2; cnt[3]+=c3; cnt[4]+=c4; cnt[5]+=c5; guard += g; lo = hi + 1;
        printf("c=%s N=%llu guard=%lld\n", A ? argv[1] : "sqrt2", (unsigned long long)hi, guard);
        for (int i = 0; i < 6; i++) { double D = cnt[i] - (double)(hi - 1) / P[i];
            printf("  p=%2d count=%lld D=%+.1f D/N^(c/2)=%+.5f D/N^(1/2)=%+.3f\n", P[i], cnt[i], D, D / pow((double)hi, cd / 2), D / sqrt((double)hi)); }
        fflush(stdout);
    }
    return 0;
}
