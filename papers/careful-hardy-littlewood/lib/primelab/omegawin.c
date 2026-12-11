/* primelab omegawin: print Omega(n) for n in [x0, x0+len), one per line (test driver for omegaseg.h).
   usage: omegawin x0 len */
#include <stdio.h>
#include "omegaseg.h"
int main(int argc, char **argv) {
    if (argc != 3) { fprintf(stderr, "usage: omegawin x0 len\n"); return 1; }
    uint64_t x0 = strtoull(argv[1], 0, 10), len = strtoull(argv[2], 0, 10);
    uint32_t *P; int np = omegaseg_primes(x0 + len, &P); uint8_t *O = malloc(len);
    omegaseg_window(x0, len, O, P, np);
    for (uint64_t i = 0; i < len; i++) printf("%d\n", O[i]);
    return 0;
}
