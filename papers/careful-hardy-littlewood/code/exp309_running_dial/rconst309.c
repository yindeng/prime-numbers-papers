/* Exp 309 theory input (no lambda): log R = sum_{p<=P} [ log(1 + 1/p) - log(1 + e^{i eps_p}/p) ] (complex),
   for eps_p = c/log p (A) and eps_p = c/sqrt(log p) (B).  Usage: ./rconst309 P c  ->  "R A re im" lines (partial sums to P). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <complex.h>
int main(int argc, char **argv) {
    uint64_t P = strtoull(argv[1], 0, 10); double c = atof(argv[2]); uint8_t *s = calloc(P / 16 + 1, 1);
    #define ISC(n) (s[(n) >> 4] & (1 << (((n) >> 1) & 7)))
    for (uint64_t i = 3; i * i <= P; i += 2) if (!ISC(i)) for (uint64_t k = i * i; k <= P; k += 2 * i) s[k >> 4] |= 1 << ((k >> 1) & 7);
    long double complex LA = 0, LB = 0;
    for (uint64_t p = 2; p <= P; p = (p == 2 ? 3 : p + 2)) {
        if (p > 2 && ISC(p)) continue;
        long double lp = logl((long double)p), ea = c / lp, eb = c / sqrtl(lp);
        LA += log1pl(1.0L / p) - clogl(1.0L + cexpl(I * ea) / p);
        LB += log1pl(1.0L / p) - clogl(1.0L + cexpl(I * eb) / p);
    }
    printf("# rconst309 P=%llu c=%g (partial sums of log R over p <= P)\n", (unsigned long long)P, c);
    printf("LOGR A %.15Lf %.15Lf\nLOGR B %.15Lf %.15Lf\n", creall(LA), cimagl(LA), creall(LB), cimagl(LB));
    return 0;
}
