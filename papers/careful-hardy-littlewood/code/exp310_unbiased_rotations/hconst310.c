/* Exp 310 theory input (no lambda): for S, f(p) = -e^{+i} if frac(p sqrt3) < 1/2 else -e^{-i}; z = -cos 1.
   log H_S(1) = sum_{p<=P} [ -log(1 - f(p)/p) + z log(1 - 1/p) ] (complex).  Also the 1/p-weighted average of f(p) for Q
   (f = -e^{2 pi i frac(p sqrt2)}) and S, as a check of the averages 0 and -cos 1.  Usage: ./hconst310 P */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <complex.h>
int main(int argc, char **argv) {
    uint64_t P = strtoull(argv[1], 0, 10); uint8_t *s = calloc(P / 16 + 1, 1);
    #define ISC(n) (s[(n) >> 4] & (1 << (((n) >> 1) & 7)))
    for (uint64_t i = 3; i * i <= P; i += 2) if (!ISC(i)) for (uint64_t k = i * i; k <= P; k += 2 * i) s[k >> 4] |= 1 << ((k >> 1) & 7);
    long double z = -cosl(1.0L), s2 = sqrtl(2.0L), s3 = sqrtl(3.0L), W = 0; long double complex LH = 0, AQ = 0, AS = 0;
    for (uint64_t p = 2; p <= P; p = (p == 2 ? 3 : p + 2)) {
        if (p > 2 && ISC(p)) continue;
        long double f3 = fmodl(p * s3, 1.0L), f2 = fmodl(p * s2, 1.0L);
        long double complex fs = -cexpl(I * (f3 < 0.5L ? 1.0L : -1.0L)), fq = -cexpl(2 * M_PI * I * f2);
        LH += -clogl(1.0L - fs / p) + z * log1pl(-1.0L / p);
        if (p > 1000) { W += 1.0L / p; AQ += fq / p; AS += fs / p; }
    }
    long double complex H = cexpl(LH);
    printf("# hconst310 P=%llu\nHS %.12Lf %.12Lf\n", (unsigned long long)P, creall(H), cimagl(H));
    printf("AVG_Q %.6Lf %.6Lf\nAVG_S %.6Lf %.6Lf (z = %.6Lf)\n", creall(AQ / W), cimagl(AQ / W), creall(AS / W), cimagl(AS / W), z);
    return 0;
}
