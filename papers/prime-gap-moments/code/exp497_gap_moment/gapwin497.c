/* Exp 497: gap census of one window [A, B) of odd numbers: segmented sieve of Eratosthenes (odd only), base primes up to
   sqrt(B) by a simple sieve.  Prints n (gaps with both ends in [A,B)), sum g, sum g^2, sum ln p (left ends), and the
   first and last prime.  Usage: ./gapwin497 A B   (A, B < 2^63; B - A arbitrary)  */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef unsigned long long u64;
int main(int argc, char **argv) {
    u64 A = strtoull(argv[1], 0, 10), B = strtoull(argv[2], 0, 10);
    u64 r = (u64)sqrtl((long double)B) + 2;
    char *bs = calloc(r + 1, 1); u64 np = 0;
    for (u64 i = 2; i <= r; i++) if (!bs[i]) { np++; for (u64 j = i * i; j <= r; j += i) bs[j] = 1; }
    u64 *P = malloc(np * sizeof(u64)); np = 0;
    for (u64 i = 3; i <= r; i++) if (!bs[i]) P[np++] = i;
    free(bs);
    const u64 SEG = 1ull << 24;             /* odd numbers per segment */
    char *seg = malloc(SEG);
    if (A % 2 == 0) A++;
    u64 last = 0, first = 0, n = 0; long double sg = 0, sg2 = 0, slp = 0;
    for (u64 lo = A; lo < B; lo += 2 * SEG) {          /* segment covers lo, lo+2, ..., lo+2(SEG-1) */
        u64 cnt = SEG; if (lo + 2 * (SEG - 1) >= B) cnt = (B - lo + 1) / 2;
        memset(seg, 0, cnt);
        for (u64 k = 0; k < np; k++) {
            u64 p = P[k]; if (p * p > lo + 2 * (cnt - 1)) break;
            u64 s = (lo + p - 1) / p * p; if (s < p * p) s = p * p; if (s % 2 == 0) s += p;
            for (u64 j = (s - lo) / 2; j < cnt; j += p) seg[j] = 1;
        }
        for (u64 j = 0; j < cnt; j++) if (!seg[j]) {
            u64 q = lo + 2 * j; if (q < 3) continue;
            if (last) { long double g = (long double)(q - last); n++; sg += g; sg2 += g * g; slp += logl((long double)last); }
            else first = q;
            last = q;
        }
    }
    printf("A=%llu B=%llu n=%llu sumg=%.0Lf sumg2=%.0Lf sumlnp=%.10Le first=%llu last=%llu\n", A, B, n, sg, sg2, slp, first, last);
    return 0;
}
