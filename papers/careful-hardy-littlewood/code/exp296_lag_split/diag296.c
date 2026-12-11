/* Exp 296, POST HOC control (diag296): identical to split296.c except that, with MODE = 1, lambda(n+1) is replaced
   by an independent fair coin (splitmix64, seed 777) for both the actual split and the replicates.
   Usage: ./diag296 X PER R SEED MODE
   Original header: Exp 296 B, C: the split of lambda(n+1) by Omega(n) against block-shuffled splits, and splits by n+1 mod 3, mod 4.
   For 2 <= n <= X: actual S_a = sum_{Omega(n)=a} lambda(n+1) (a = 1..12); R replicates in which the Omega(n) labels are
   permuted at random within aligned blocks of BS consecutive n (local class frequencies and the total kept exactly);
   residue parts A_{q,r} = sum_{n+1 = r mod q} lambda(n+1) for q = 3 (r = 0,1,2) and q = 4 (r = 0..3).
   Checkpoints at block ends, from 1e6, PER per decade.  Omega from lib/primelab/omegaseg.h.
   Usage: ./split296 X PER R SEED > out
   Line: "X x  N_1..N_12  S_1..S_12  A30 A31 A32 A40 A41 A42 A43  then R groups of 12 replicate sums" */
#include <stdio.h>
#include <string.h>
#include <omp.h>
#include "../../lib/primelab/omegaseg.h"
#define AM 13
#define BS 16384
static inline uint64_t sm64(uint64_t *s) { uint64_t z = (*s += 0x9e3779b97f4a7c15ULL); z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; return z ^ (z >> 31); }
int main(int argc, char **argv) {
    uint64_t X = strtoull(argv[1], 0, 10); int PER = atoi(argv[2]), R = atoi(argv[3]); uint64_t seed = strtoull(argv[4], 0, 10); int MODE = argc > 5 ? atoi(argv[5]) : 0; uint64_t cs = 777;
    const uint64_t C = (uint64_t)BS * 8192;                          /* window = 8192 blocks */
    uint32_t *P; int np = omegaseg_primes(X + BS + 2, &P); uint8_t *O = malloc(C + 1);
    int64_t N[AM] = {0}, S[AM] = {0}, A[7] = {0}; int64_t *RS = calloc((size_t)R * AM, sizeof(int64_t));
    uint64_t *st = malloc(sizeof(uint64_t) * R); for (int r = 0; r < R; r++) st[r] = seed * 1000003ULL + r * 7919ULL + 1;
    int gi = 0; double next = 1e6;
    printf("# split296 X=%llu PER=%d R=%d SEED=%llu BS=%d\n", (unsigned long long)X, PER, R, (unsigned long long)seed, BS);
    for (uint64_t x0 = 2; x0 <= X; x0 += C) {
        uint64_t len = C; if (x0 + len > X + 1) len = X + 1 - x0;
        omegaseg_window(x0, len + 1, O, P, np);
        uint8_t *Lb = malloc(len + 1); for (uint64_t i = 0; i <= len; i++) Lb[i] = MODE ? (uint8_t)(sm64(&cs) & 1) : (O[i] & 1);
        uint64_t nb = (len + BS - 1) / BS;
        for (uint64_t b = 0; b < nb; b++) {
            uint64_t i0 = b * BS, i1 = i0 + BS; if (i1 > len) i1 = len;
            for (uint64_t i = i0; i < i1; i++) {
                int a = O[i]; if (a >= AM) a = 0; int l1 = Lb[i + 1] ? -1 : 1; uint64_t m = x0 + i + 1;
                N[a]++; S[a] += l1; A[m % 3] += l1; A[3 + m % 4] += l1;
            }
            #pragma omp parallel for schedule(static)
            for (int r = 0; r < R; r++) {
                uint8_t lab[BS]; int n = (int)(i1 - i0); memcpy(lab, O + i0, n);
                uint64_t s_ = st[r];
                for (int k = n - 1; k > 0; k--) { int j = (int)(((sm64(&s_) >> 32) * (uint64_t)(k + 1)) >> 32); uint8_t t = lab[k]; lab[k] = lab[j]; lab[j] = t; }
                st[r] = s_;
                int32_t loc[AM] = {0};                                  /* local sums: no false sharing between replicates */
                for (int k = 0; k < n; k++) { int a = lab[k]; if (a >= AM) a = 0; loc[a] += Lb[i0 + k + 1] ? -1 : 1; }
                int64_t *rs = RS + (size_t)r * AM; for (int a = 0; a < AM; a++) rs[a] += loc[a];
            }
            uint64_t nend = x0 + i1 - 1;
            if ((double)nend >= next) {
                printf("X %llu", (unsigned long long)nend);
                for (int a = 1; a < AM; a++) printf(" %lld", (long long)N[a]);
                for (int a = 1; a < AM; a++) printf(" %lld", (long long)S[a]);
                for (int k = 0; k < 7; k++) printf(" %lld", (long long)A[k]);
                for (int r = 0; r < R; r++) for (int a = 1; a < AM; a++) printf(" %lld", (long long)RS[(size_t)r * AM + a]);
                printf("\n"); fflush(stdout);
                while ((double)nend >= next) { gi++; next = 1e6 * pow(10.0, (double)gi / PER); }
            }
        }
        free(Lb);
    }
    return 0;
}
