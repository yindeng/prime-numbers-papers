/* Exp 308 theory input (no lambda): log H_A(1) = sum_{p<=P} [ -log(1 - eps_p/p) + (1-2 theta) log(1 - 1/p) ],
   eps_p = -1 if p in A else +1, for A_theta = {p : frac(p sqrt2) < theta}, theta = 0.1..0.9, plus A = {frac(p sqrt3) < 1/2}
   and A = {p = 3 mod 4}.  Also the measured density of each A among primes <= P.  Usage: ./hconst308 P */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
int main(int argc, char **argv) {
    uint64_t P = strtoull(argv[1], 0, 10); uint8_t *c = calloc(P / 16 + 1, 1);
    #define ISC(n) (c[(n) >> 4] & (1 << (((n) >> 1) & 7)))
    for (uint64_t i = 3; i * i <= P; i += 2) if (!ISC(i)) for (uint64_t k = i * i; k <= P; k += 2 * i) c[k >> 4] |= 1 << ((k >> 1) & 7);
    long double s2 = sqrtl(2.0L), s3 = sqrtl(3.0L);
    int NS = 11; long double th[11]; for (int j = 0; j < 9; j++) th[j] = 0.1L * (j + 1); th[9] = 0.5L; th[10] = 0.5L;
    long double lh[11] = {0}; uint64_t in[11] = {0}, np = 0; long double lc = 0; uint64_t inc = 0;
    for (uint64_t p = 2; p <= P; p = (p == 2 ? 3 : p + 2)) {
        if (p > 2 && ISC(p)) continue;
        np++; long double f2 = fmodl(p * s2, 1.0L), f3 = fmodl(p * s3, 1.0L), l1 = log1pl(-1.0L / p);
        for (int j = 0; j < NS; j++) {
            int a = (j < 10) ? (f2 < th[j]) : (f3 < 0.5L); long double eps = a ? -1 : 1;
            lh[j] += -log1pl(-eps / p) + (1 - 2 * th[j]) * l1; in[j] += a;
        }
        int a = (p % 4 == 3); lc += -log1pl((a ? 1.0L : -1.0L) / p) + 0 * l1; inc += a;   /* theta = 1/2: (1-2 theta) = 0 */
    }
    printf("# hconst308 P=%llu primes=%llu\n", (unsigned long long)P, (unsigned long long)np);
    for (int j = 0; j < 9; j++) printf("H set=sqrt2_%.1Lf theta=%.1Lf density=%.6f H=%.8Lf\n", th[j], th[j], (double)in[j] / np, expl(lh[j]));
    printf("H set=sqrt3_0.5 theta=0.5 density=%.6f H=%.8Lf\n", (double)in[10] / np, expl(lh[10]));
    printf("H set=mod4_3 theta=0.5 density=%.6f H=%.8Lf\n", (double)inc / np, expl(lc));
    return 0;
}
