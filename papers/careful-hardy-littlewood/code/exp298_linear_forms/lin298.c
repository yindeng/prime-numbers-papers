/* Exp 298: the parity principle for linear forms.  For n <= N and each (d, h) in PAIRS:
     C   = sum_{2<=n<=N} lambda(n) lambda(d n + h),
     C_a = sum_{2<=n<=N, Omega(n)=a} lambda(d n + h)   (a = 1..8), with N_a = #{n : Omega(n) = a},
   printed at n <= N/10 and n <= N.  Omega(n) from lib/primelab/omegaseg.h; Omega(d n + h) by a linear sieve over the
   progression (for each prime p <= sqrt(dN+h): n = -h d^{-1} mod p, or every n if p | d and p | h).
   Usage: ./lin298 N d1:h1,d2:h2,... > out */
#include <stdio.h>
#include <string.h>
#include <omp.h>
#include "../../lib/primelab/omegaseg.h"
typedef unsigned __int128 u128;
static uint64_t powm(uint64_t a, uint64_t e, uint64_t m) { uint64_t r = 1; a %= m; while (e) { if (e & 1) r = (u128)r * a % m; a = (u128)a * a % m; e >>= 1; } return r; }
#define AM 9
int main(int argc, char **argv) {
    uint64_t N = strtoull(argv[1], 0, 10);
    uint32_t *Pn; int npn = omegaseg_primes(N, &Pn); uint8_t *O = malloc(N + 1); omegaseg_window(0, N + 1, O, Pn, npn);
    printf("# lin298 N=%llu\n", (unsigned long long)N);
    char *spec = strdup(argv[2]); char *tok = strtok(spec, ",");
    while (tok) {
        uint64_t d = strtoull(tok, 0, 10); char *c = strchr(tok, ':'); int64_t h = atoll(c + 1);
        uint64_t vmax = d * N + (uint64_t)h; uint32_t *P; int np = omegaseg_primes(vmax, &P);
        int64_t *R = malloc(sizeof(int64_t) * np);          /* R[i] = residue class of n hit by P[i]; -1 none; -2 all */
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < np; i++) { uint64_t p = P[i];
            if (d % p == 0) R[i] = ((h % (int64_t)p) == 0) ? -2 : -1;
            else { uint64_t inv = powm(d % p, p - 2, p); int64_t hm = ((h % (int64_t)p) + (int64_t)p) % (int64_t)p; R[i] = (int64_t)((u128)((p - (uint64_t)hm) % p) * inv % p); } }
        int64_t C[2] = {0, 0}, Ca[2][AM], Na[2][AM]; memset(Ca, 0, sizeof Ca); memset(Na, 0, sizeof Na);
        const uint64_t S = 1 << 22;
        #pragma omp parallel
        { uint64_t *rem = malloc(sizeof(uint64_t) * S); uint8_t *ob = malloc(S); int64_t lC[2] = {0, 0}, lCa[2][AM], lNa[2][AM]; memset(lCa, 0, sizeof lCa); memset(lNa, 0, sizeof lNa);
          #pragma omp for schedule(dynamic)
          for (uint64_t lo = 2; lo <= N; lo += S) {
              uint64_t hi = lo + S - 1; if (hi > N) hi = N; uint64_t cnt = hi - lo + 1;
              memset(ob, 0, cnt);
              for (uint64_t i = 0; i < cnt; i++) rem[i] = d * (lo + i) + (uint64_t)h;
              uint64_t vhi = d * hi + (uint64_t)h;
              for (int k = 0; k < np; k++) { uint64_t p = P[k]; if (p * p > vhi) break; if (R[k] == -1) continue;
                  uint64_t s, step;
                  if (R[k] == -2) { s = lo; step = 1; } else { uint64_t r = (uint64_t)R[k]; s = lo + ((r + p - lo % p) % p); step = p; }
                  for (uint64_t n = s; n <= hi; n += step) { uint64_t v = rem[n - lo]; int e = 0; while (v % p == 0) { v /= p; e++; } rem[n - lo] = v; ob[n - lo] += e; } }
              for (uint64_t i = 0; i < cnt; i++) { uint64_t n = lo + i; int om = ob[i] + (rem[i] > 1); int lf = (om & 1) ? -1 : 1; int ln = (O[n] & 1) ? -1 : 1; int a = O[n] < AM ? O[n] : 0;
                  for (int t = 0; t < 2; t++) { if (t == 0 && n > N / 10) continue; lC[t] += ln * lf; if (a) { lCa[t][a] += lf; lNa[t][a]++; } } }
          }
          #pragma omp critical
          { for (int t = 0; t < 2; t++) { C[t] += lC[t]; for (int a = 0; a < AM; a++) { Ca[t][a] += lCa[t][a]; Na[t][a] += lNa[t][a]; } } }
          free(rem); free(ob); }
        for (int t = 0; t < 2; t++) { printf("D %llu %lld %llu %lld", (unsigned long long)d, (long long)h, (unsigned long long)(t ? N : N / 10), (long long)C[t]);
            for (int a = 1; a < AM; a++) printf(" %lld %lld", (long long)Ca[t][a], (long long)Na[t][a]); printf("\n"); }
        fflush(stdout); free(P); free(R); tok = strtok(NULL, ",");
    }
    return 0;
}
