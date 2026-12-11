/* Exp 300: the parity principle with several conditions.  For 2 <= n <= N (counts capped at K = 8):
   A[a][b]    : count and sum of lambda(n+2) over n with Omega(n) = a, Omega(n+1) = b; also sum of Omega(n+2) (control)
   B[a][c]    : count and sum of lambda(n+1) over n with Omega(n) = a, Omega(n+2) = c
   C[a][b][c] : count and sum of lambda(n+3) over n with Omega(n) = a, Omega(n+1) = b, Omega(n+2) = c
   Omega from lib/primelab/omegaseg.h, streamed in windows.  Usage: ./multi300 N > out */
#include <stdio.h>
#include <string.h>
#include "../../lib/primelab/omegaseg.h"
#define K 9
int main(int argc, char **argv) {
    uint64_t N = strtoull(argv[1], 0, 10); const uint64_t W = 1ULL << 27;
    uint32_t *P; int np = omegaseg_primes(N + 4, &P); uint8_t *O = malloc(W + 4);
    static int64_t An[K][K], As[K][K], Ao[K][K], Bn[K][K], Bs[K][K], Cn[K][K][K], Cs[K][K][K];
    for (uint64_t x0 = 2; x0 <= N; x0 += W) {
        uint64_t len = W; if (x0 + len > N + 1) len = N + 1 - x0;
        omegaseg_window(x0, len + 3, O, P, np);
        for (uint64_t i = 0; i < len; i++) {
            int a = O[i] < K - 1 ? O[i] : K - 1, b = O[i + 1] < K - 1 ? O[i + 1] : K - 1, c = O[i + 2] < K - 1 ? O[i + 2] : K - 1;
            int l1 = (O[i + 1] & 1) ? -1 : 1, l2 = (O[i + 2] & 1) ? -1 : 1, l3 = (O[i + 3] & 1) ? -1 : 1;
            An[a][b]++; As[a][b] += l2; Ao[a][b] += O[i + 2]; Bn[a][c]++; Bs[a][c] += l1; Cn[a][b][c]++; Cs[a][b][c] += l3;
        }
    }
    printf("# multi300 N=%llu (counts capped at %d)\n", (unsigned long long)N, K - 1);
    for (int a = 1; a < K; a++) for (int b = 1; b < K; b++) printf("A %d %d %lld %lld %lld\n", a, b, (long long)An[a][b], (long long)As[a][b], (long long)Ao[a][b]);
    for (int a = 1; a < K; a++) for (int c = 1; c < K; c++) printf("B %d %d %lld %lld\n", a, c, (long long)Bn[a][c], (long long)Bs[a][c]);
    for (int a = 1; a < K; a++) for (int b = 1; b < K; b++) for (int c = 1; c < K; c++) if (Cn[a][b][c]) printf("C %d %d %d %lld %lld\n", a, b, c, (long long)Cn[a][b][c], (long long)Cs[a][b][c]);
    return 0;
}
