/* Exp 306 post hoc (review): scan L(x) for every x in [A, B] and report the intervals where L(x) > 0 (where the zero of
   P_x near -1 is inside the unit circle).  Omega from lib/primelab/omegaseg.h.  Usage: ./scan306 A B */
#include <stdio.h>
#include "../../lib/primelab/omegaseg.h"
int main(int argc, char **argv) {
    uint64_t A = strtoull(argv[1], 0, 10), B = strtoull(argv[2], 0, 10); uint32_t *P; int np = omegaseg_primes(B + 1, &P);
    uint8_t *O = malloc(B); omegaseg_window(1, B, O, P, np);
    int64_t L = 0, maxL = -1, nint = 0, npos = 0; uint64_t start = 0, argmax = 0, last = 0; int in = 0;
    for (uint64_t n = 1; n <= B; n++) {
        L += (O[n - 1] & 1) ? -1 : 1;
        if (n < A) continue;
        if (L > 0) { npos++; last = n; if (!in) { in = 1; start = n; nint++; } if (L > maxL) { maxL = L; argmax = n; } }
        else if (in) { in = 0; if (nint <= 20 || n > B - 1000000) printf("I %llu %llu\n", (unsigned long long)start, (unsigned long long)(n - 1)); }
    }
    printf("# x in [%llu, %llu]: %lld maximal intervals with L(x) > 0, %lld values of x with L(x) > 0, max L = %lld at x = %llu; last x with L > 0: %llu\n",
           (unsigned long long)A, (unsigned long long)B, (long long)nint, (long long)npos, (long long)maxL, (unsigned long long)argmax, (unsigned long long)last);
    return 0;
}
