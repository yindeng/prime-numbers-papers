/* Exp 306 post hoc: Omega histogram for n <= X (single window from 1), Omega from lib/primelab/omegaseg.h.
   Usage: ./polya306 X  ->  "N X k count" */
#include <stdio.h>
#include "../../lib/primelab/omegaseg.h"
int main(int argc, char **argv) {
    uint64_t X = strtoull(argv[1], 0, 10); uint32_t *P; int np = omegaseg_primes(X + 1, &P);
    uint8_t *O = malloc(X); omegaseg_window(1, X, O, P, np); int64_t N[64] = {0};
    for (uint64_t i = 0; i < X; i++) N[O[i]]++;
    for (int k = 0; k < 64; k++) if (N[k]) printf("N %llu %d %lld\n", (unsigned long long)X, k, (long long)N[k]);
    return 0;
}
