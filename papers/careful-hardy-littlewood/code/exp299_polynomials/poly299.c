/* Exp 299: lambda(f(n)) for polynomials f, against lambda(n) and Omega(n).
   For each f and 2 <= n <= N_f: S_all = sum lambda(f(n)), S_cross = sum lambda(n) lambda(f(n)), S_a = sum_{Omega(n)=a}
   lambda(f(n)) with N_a (a = 1..8), printed at N_f/10 and N_f.  lambda(n) from lib omegaseg (to N+2); lambda(f(n)) by
   factoring (lib pollard.h) for irreducible f, from the factors' lambda for reducible f, and exactly for the controls.
   Usage: ./poly299 N NCUBIC > out */
#include <stdio.h>
#include <string.h>
#include <omp.h>
#include "../../lib/primelab/omegaseg.h"
#include "../../lib/primelab/pollard.h"
#define AM 9
#define NF 13
static const char *NAME[NF] = {"n^2+1", "n^2+n+1", "n^2+2", "2n^2+1", "n^2-2", "n^2-n+41", "n^3+2", "n(n+2)", "n^2-1", "n(n+1)(n+2)", "CTRL n^3", "CTRL n(n+1)^2", "CTRL 2n^2"};
static uint8_t *O;
static inline int lam(uint64_t m) { return (O[m] & 1) ? -1 : 1; }
static inline int lamf(int f, uint64_t n) {
    switch (f) {
    case 0: return (Omega(n * n + 1) & 1) ? -1 : 1;
    case 1: return (Omega(n * n + n + 1) & 1) ? -1 : 1;
    case 2: return (Omega(n * n + 2) & 1) ? -1 : 1;
    case 3: return (Omega(2 * n * n + 1) & 1) ? -1 : 1;
    case 4: return (Omega(n * n - 2) & 1) ? -1 : 1;
    case 5: return (Omega(n * n - n + 41) & 1) ? -1 : 1;
    case 6: return (Omega(n * n * n + 2) & 1) ? -1 : 1;
    case 7: return lam(n) * lam(n + 2);
    case 8: return lam(n - 1) * lam(n + 1);
    case 9: return lam(n) * lam(n + 1) * lam(n + 2);
    case 10: return lam(n);                 /* lambda(n^3) = lambda(n)^3 = lambda(n) */
    case 11: return lam(n);                 /* lambda(n (n+1)^2) = lambda(n) */
    default: return -1;                     /* lambda(2 n^2) = lambda(2) = -1 */
    }
}
int main(int argc, char **argv) {
    uint64_t N = strtoull(argv[1], 0, 10), NC = strtoull(argv[2], 0, 10);
    uint32_t *P; int np = omegaseg_primes(N + 3, &P); O = malloc(N + 3); omegaseg_window(0, N + 3, O, P, np); pollard_init();
    printf("# poly299 N=%llu NCUBIC=%llu\n", (unsigned long long)N, (unsigned long long)NC);
    for (int f = 0; f < NF; f++) {
        uint64_t Nf = (f == 6) ? NC : N;
        int64_t S[2] = {0, 0}, X[2] = {0, 0}, Sa[2][AM], Na[2][AM]; memset(Sa, 0, sizeof Sa); memset(Na, 0, sizeof Na);
        #pragma omp parallel
        { int64_t lS[2] = {0, 0}, lX[2] = {0, 0}, lSa[2][AM], lNa[2][AM]; memset(lSa, 0, sizeof lSa); memset(lNa, 0, sizeof lNa);
          #pragma omp for schedule(dynamic, 4096)
          for (uint64_t n = 2; n <= Nf; n++) {
              int lf = lamf(f, n), ln = lam(n), a = O[n] < AM ? O[n] : 0;
              for (int t = 0; t < 2; t++) { if (t == 0 && n > Nf / 10) continue; lS[t] += lf; lX[t] += ln * lf; if (a) { lSa[t][a] += lf; lNa[t][a]++; } }
          }
          #pragma omp critical
          { for (int t = 0; t < 2; t++) { S[t] += lS[t]; X[t] += lX[t]; for (int a = 0; a < AM; a++) { Sa[t][a] += lSa[t][a]; Na[t][a] += lNa[t][a]; } } } }
        for (int t = 0; t < 2; t++) { printf("F %d \"%s\" %llu %lld %lld", f, NAME[f], (unsigned long long)(t ? Nf : Nf / 10), (long long)S[t], (long long)X[t]);
            for (int a = 1; a < AM; a++) printf(" %lld %lld", (long long)Sa[t][a], (long long)Na[t][a]); printf("\n"); }
        fflush(stdout);
    }
    return 0;
}
