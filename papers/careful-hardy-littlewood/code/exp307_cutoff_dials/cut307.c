/* Exp 307: for n <= X, the parity of the number of prime factors (with multiplicity) <= y_j, for thresholds y_j (sorted).
   fwd_j = sum_{n<=X} (-1)^{Omega_{<=y_j}(n)},  rev_j = sum_{n<=X} (-1)^{Omega_{>y_j}(n)}.  The last threshold is y = X (fwd = L(X)).
   Usage: ./cut307 X  (thresholds: 10, 100, X^{1/u} for u in UG, X/K for K in KG, X).  Output "T label y fwd rev".
   Method: segmented trial division by primes <= sqrt(X); a cofactor > 1 is a prime > sqrt(X).  Per n a bitmask toggles
   the band of each prime factor; masks are histogrammed per thread and expanded at the end. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#define NT_MAX 30
static double UG[] = {10, 8, 6, 5, 4, 3, 2.5, 2.25, 2, 1.75, 1.5, 1.25};
static int KG[] = {100, 30, 10, 5, 3, 2};
int main(int argc, char **argv) {
    uint64_t X = strtoull(argv[1], 0, 10);
    uint64_t th[NT_MAX]; char lab[NT_MAX][24]; int nt = 0;
    th[nt] = 10; strcpy(lab[nt++], "y=10"); th[nt] = 100; strcpy(lab[nt++], "y=100");
    for (int i = 0; i < 12; i++) { th[nt] = (uint64_t)floorl(powl((long double)X, 1.0L / UG[i])); sprintf(lab[nt++], "u=%g", UG[i]); }
    for (int i = 0; i < 6; i++) { th[nt] = X / KG[i]; sprintf(lab[nt++], "K=%d", KG[i]); }
    th[nt] = X; strcpy(lab[nt++], "all");
    for (int i = 0; i < nt; i++) for (int j = i + 1; j < nt; j++) if (th[j] < th[i]) {   /* sort with labels */
        uint64_t t = th[i]; th[i] = th[j]; th[j] = t; char b[24]; strcpy(b, lab[i]); strcpy(lab[i], lab[j]); strcpy(lab[j], b); }
    uint64_t r = (uint64_t)sqrtl((long double)X); while (r * r > X) r--; while ((r + 1) * (r + 1) <= X) r++;
    char *isc = calloc(r + 1, 1); uint32_t *P = malloc(sizeof(uint32_t) * (r + 1)); uint8_t *PB = malloc(r + 1); int np = 0;
    for (uint64_t i = 2; i <= r; i++) if (!isc[i]) { P[np] = i; int b = 0; while (b < nt && i > th[b]) b++; PB[np++] = b; for (uint64_t k = i * i; k <= r; k += i) isc[k] = 1; }
    int NTH = omp_get_max_threads(); size_t NM = (size_t)1 << nt;
    int64_t **H = malloc(sizeof(int64_t *) * NTH); for (int t = 0; t < NTH; t++) H[t] = calloc(NM, sizeof(int64_t));
    const uint64_t S = 1ULL << 22; uint64_t nseg = (X + S - 1) / S;
    #pragma omp parallel
    {
        int tid = omp_get_thread_num(); uint64_t *rem = malloc(S * 8); uint32_t *mk = malloc(S * 4); int64_t *Ht = H[tid];
        #pragma omp for schedule(dynamic)
        for (uint64_t s = 0; s < nseg; s++) {
            uint64_t lo = 1 + s * S, hi = lo + S; if (hi > X + 1) hi = X + 1; uint64_t len = hi - lo;
            for (uint64_t i = 0; i < len; i++) { rem[i] = lo + i; mk[i] = 0; }
            for (int q = 0; q < np; q++) {
                uint64_t p = P[q]; uint32_t bit = 1u << PB[q];
                uint64_t st = ((lo + p - 1) / p) * p;
                for (uint64_t k = st - lo; k < len; k += p) { do { rem[k] /= p; mk[k] ^= bit; } while (rem[k] % p == 0); }
            }
            for (uint64_t i = 0; i < len; i++) {
                uint32_t m = mk[i];
                if (rem[i] > 1) { int b = 0; while (b < nt && rem[i] > th[b]) b++; m ^= 1u << b; }
                Ht[m]++;
            }
        }
        free(rem); free(mk);
    }
    int64_t fwd[NT_MAX] = {0}, rev[NT_MAX] = {0};
    for (size_t m = 0; m < NM; m++) {
        int64_t c = 0; for (int t = 0; t < NTH; t++) c += H[t][m]; if (!c) continue;
        uint32_t pre = 0, par = 0; uint32_t bits[NT_MAX];
        for (int j = 0; j < nt; j++) { par ^= (m >> j) & 1; bits[j] = par; }
        uint32_t lam = bits[nt - 1];
        for (int j = 0; j < nt; j++) { fwd[j] += bits[j] ? -c : c; rev[j] += (bits[j] ^ lam) ? -c : c; }
        (void)pre;
    }
    printf("# cut307 X=%llu thresholds=%d\n", (unsigned long long)X, nt);
    for (int j = 0; j < nt; j++) printf("T %s %llu %lld %lld\n", lab[j], (unsigned long long)th[j], (long long)fwd[j], (long long)rev[j]);
    return 0;
}
