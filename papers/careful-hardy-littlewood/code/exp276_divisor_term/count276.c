/* Exp 276: exact counts of p | a_n, a_n = floor(n^{3/2}), 2 <= n <= N, for p in {2,3,5,7,11,13};
   prints (count - (N-1)/p)/N^{3/4} at each checkpoint. Usage: ./count276 N1 N2 ... (increasing) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef unsigned __int128 u128;
static uint64_t isq(u128 v) { uint64_t x = (uint64_t)sqrtl((long double)v); while ((u128)(x+1)*(x+1) <= v) x++; while ((u128)x*x > v) x--; return x; }
int main(int argc, char **argv) {
    int P[6] = {2,3,5,7,11,13}; long double cnt[6] = {0}; int k = 1;
    uint64_t Nmax = strtoull(argv[argc-1], 0, 10), next = strtoull(argv[1], 0, 10);
    for (uint64_t n = 2; n <= Nmax; n++) {
        uint64_t a = isq((u128)n * n * n);
        for (int i = 0; i < 6; i++) if (a % P[i] == 0) cnt[i] += 1;
        if (n == next) {
            printf("N=%llu", (unsigned long long)n);
            for (int i = 0; i < 6; i++) printf("  p=%d:%+.5Lf", P[i], (cnt[i] - (long double)(n - 1) / P[i]) / powl((long double)n, 0.75L));
            printf("\n"); fflush(stdout);
            if (++k < argc) next = strtoull(argv[k], 0, 10);
        }
    }
    return 0;
}
