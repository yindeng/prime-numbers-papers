/* Exp 271: count n <= N (n >= 2) with m = round(sqrt n) dividing a = floor(n^{3/2}), a > m
   ("m-forced"), and with m even, n - m^2 odd, m/2 > 1 dividing a ("m/2-forced"); compare
   with (2/3)sqrt(8/3) N^{3/4} and sqrt(8/3) N^{3/4}.  Usage: ./lemma271 N1 N2 ...      */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef unsigned __int128 u128;
static uint64_t isqrt128(u128 v) { uint64_t x = (uint64_t)sqrtl((long double)v);
    while ((u128)(x + 1) * (x + 1) <= v) x++; while ((u128)x * x > v) x--; return x; }
int main(int argc, char **argv) {
    int k = 1; uint64_t N = strtoull(argv[argc - 1], 0, 10);
    uint64_t F = 0, G = 0;
    for (uint64_t n = 2; n <= N; n++) {
        uint64_t s = (uint64_t)sqrtl((long double)n); while ((s + 1) * (s + 1) <= n) s++; while (s * s > n) s--;
        uint64_t m = (n - s * s > s) ? s + 1 : s;
        uint64_t a = isqrt128((u128)n * n * n);
        int64_t t = (int64_t)n - (int64_t)(m * m);
        if (a > m && a % m == 0) F++;
        else if (!(m & 1) && (t & 1) && m / 2 > 1 && a % (m / 2) == 0) G++;
        if (k < argc - 1 && n == strtoull(argv[k], 0, 10)) {
            double q = pow((double)n, 0.75);
            printf("N=%llu m-forced=%llu ratio=%.5f (pred %.5f) | m-forced + m/2-forced=%llu ratio=%.5f (pred %.5f)\n",
                   (unsigned long long)n, (unsigned long long)F, F / q, 2.0 / 3 * sqrt(8.0 / 3), (unsigned long long)(F + G), (F + G) / q, sqrt(8.0 / 3));
            fflush(stdout); k++;
        }
    }
    double q = pow((double)N, 0.75);
    printf("N=%llu m-forced=%llu ratio=%.5f (pred %.5f) | m-forced + m/2-forced=%llu ratio=%.5f (pred %.5f)\n",
           (unsigned long long)N, (unsigned long long)F, F / q, 2.0 / 3 * sqrt(8.0 / 3), (unsigned long long)(F + G), (F + G) / q, sqrt(8.0 / 3));
    return 0;
}
