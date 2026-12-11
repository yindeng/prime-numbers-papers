/* Exp 296 A: B_h(x) = sum_{17 <= p <= x} lambda(p+h) for the lags in HL, at checkpoints from 1e4 (PER per decade).
   Omega from lib/primelab/omegaseg.h on windows [x0-12, x0+len+12].
   Usage: ./lag296 X PER > out   (lines "X x pi B_h1 B_h2 ...", lags listed in the header) */
#include <stdio.h>
#include "../../lib/primelab/omegaseg.h"
static const int HL[] = {-12, -8, -6, -4, -3, -2, -1, 1, 2, 3, 4, 6, 8, 12};
#define NH 14
int main(int argc, char **argv) {
    uint64_t X = strtoull(argv[1], 0, 10); int PER = atoi(argv[2]); uint64_t C = 1ULL << 27;
    uint32_t *P; int np = omegaseg_primes(X + 14, &P); uint8_t *O = malloc(C + 32);
    int64_t B[NH] = {0}, pi = 0; int gi = 0; double next = 1e4;
    printf("# lag296 X=%llu PER=%d lags", (unsigned long long)X, PER); for (int j = 0; j < NH; j++) printf(" %d", HL[j]); printf("\n");
    for (uint64_t x0 = 17; x0 <= X; x0 += C) {
        uint64_t len = C; if (x0 + len > X + 1) len = X + 1 - x0;
        omegaseg_window(x0 - 12, len + 25, O, P, np);          /* O[i] = Omega(x0 - 12 + i) */
        for (uint64_t i = 0; i < len; i++) {
            uint64_t n = x0 + i;
            if (O[i + 12] == 1) { pi++; for (int j = 0; j < NH; j++) B[j] += (O[i + 12 + HL[j]] & 1) ? -1 : 1; }
            if ((double)n >= next) {
                printf("X %llu %lld", (unsigned long long)n, (long long)pi); for (int j = 0; j < NH; j++) printf(" %lld", (long long)B[j]);
                printf("\n"); fflush(stdout); gi++; next = 1e4 * pow(10.0, (double)gi / PER);
            }
        }
    }
    return 0;
}
