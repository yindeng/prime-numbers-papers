/* Exp 295: running sums of the neighbour's parity split by the factor count of n.
   S_a(x) = sum_{2<=n<=x, Omega(n)=a} lambda(n+1),  N_a(x) = #{2<=n<=x : Omega(n)=a},  a = 1..AM-1,
   and L(x) = sum_{2<=n<=x} lambda(n+1) = (Liouville summatory function at x+1).  Omega from lib/primelab/omegaseg.h.
   Usage: ./count295 X PER > out    (checkpoints from 1e4 at PER per decade; line "X x L S_1 N_1 ... S_20 N_20") */
#include <stdio.h>
#include "../../lib/primelab/omegaseg.h"
#define AM 21
int main(int argc, char **argv) {
    uint64_t X = strtoull(argv[1], 0, 10); int PER = atoi(argv[2]); uint64_t C = 1ULL << 27;
    uint32_t *P; int np = omegaseg_primes(X + 2, &P); uint8_t *O = malloc(C + 1);
    int64_t S[64] = {0}, N[64] = {0}, L = 0; int gi = 0; double next = 1e4;
    printf("# count295 X=%llu PER=%d\n", (unsigned long long)X, PER);
    for (uint64_t x0 = 2; x0 <= X; x0 += C) {
        uint64_t len = C; if (x0 + len > X + 1) len = X + 1 - x0;
        omegaseg_window(x0, len + 1, O, P, np);
        for (uint64_t i = 0; i < len; i++) {
            uint64_t n = x0 + i; int a = O[i], l1 = (O[i + 1] & 1) ? -1 : 1;
            S[a] += l1; N[a]++; L += l1;
            if ((double)n >= next) {
                printf("X %llu %lld", (unsigned long long)n, (long long)L);
                for (int k = 1; k < AM; k++) printf(" %lld %lld", (long long)S[k], (long long)N[k]);
                printf("\n"); fflush(stdout); gi++; next = 1e4 * pow(10.0, (double)gi / PER);
            }
        }
    }
    return 0;
}
