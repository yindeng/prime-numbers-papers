/* Exp 305 (A): cumulative histogram N_k(X) = #{1 <= n <= X : Omega(n) = k} at checkpoints X = 10^8, 10^9, 10^10, 10^11
   (or up to argv[1]).  Omega from lib/primelab/omegaseg.h, in chunks of 10^9.  Output: "N X k count". */
#include <stdio.h>
#include "../../lib/primelab/omegaseg.h"
#define KM 64
int main(int argc, char **argv) {
    uint64_t XMAX = argc > 1 ? strtoull(argv[1], 0, 10) : 100000000000ULL, C = 1000000000ULL;
    uint32_t *P; int np = omegaseg_primes(XMAX + 1, &P);
    uint8_t *O = malloc(C); int64_t N[KM] = {0};
    uint64_t next = 100000000ULL, lo = 1;
    while (lo <= XMAX) {
        uint64_t hi = lo + C - 1; if (hi > XMAX) hi = XMAX; if (hi > next) hi = next;   /* stop exactly at checkpoints */
        omegaseg_window(lo, hi - lo + 1, O, P, np);
        for (uint64_t i = 0; i < hi - lo + 1; i++) N[O[i]]++;
        if (hi == next || hi == XMAX) {
            for (int k = 0; k < KM; k++) if (N[k]) printf("N %llu %d %lld\n", (unsigned long long)hi, k, (long long)N[k]);
            fflush(stdout); next *= 10;
        }
        lo = hi + 1;
    }
    return 0;
}
