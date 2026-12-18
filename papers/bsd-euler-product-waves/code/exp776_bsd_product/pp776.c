/* Exp 776: partial Euler product at s = 1 over good primes 5 <= p <= X, p not in badprimes:
   L(x) = sum log(N_p / p) = sum log(1 - a_p/p + 1/p), for E in short form y^2 = x^3 + A x + B (curve scaled by 6;
   same a_p for p > 3).  a_p by lib/primelab/ecbsgs.h (brute force for p < 2000; bsgs above, retried with new
   seeds, brute force as last resort).  Output "C x L npr" at x = exp(t), t = T0 + k*DT, T0 = ln 1e3, DT = 0.005.
   Usage: pp776 A B badprimes_csv X                                                                             */
#include "ecbsgs.h"
#include <omp.h>
int main(int argc, char **argv) {
    long long A = atoll(argv[1]), B = atoll(argv[2]); u64 X = strtoull(argv[4], 0, 10);
    long bad[16]; int nb = 0; char *s = argv[3]; while (*s) { bad[nb++] = strtol(s, &s, 10); if (*s == ',') s++; }
    char *comp = calloc(X + 1, 1);
    for (u64 q = 2; q * q <= X; q++) if (!comp[q]) for (u64 m = q * q; m <= X; m += q) comp[m] = 1;
    long double L = 0; long npr = 0, retries = 0, brutes = 0;
    const double T0 = log(1e3), DT = 0.005; long k = 0; double nextc = exp(T0);
    const u64 BL = 1 << 20; long long *ap = malloc(sizeof(long long) * BL);
    for (u64 b0 = 5; b0 <= X; b0 += BL) {
        u64 b1 = b0 + BL; if (b1 > X + 1) b1 = X + 1;
        #pragma omp parallel reduction(+:retries,brutes)
        {
            u64 seed = 0x9E3779B97F4A7C15ULL ^ (b0 * 1315423911ULL) ^ ((u64) omp_get_thread_num() << 32);
            #pragma omp for schedule(dynamic, 1024)
            for (u64 p = b0; p < b1; p++) {
                if (comp[p]) continue;
                A_ = (u64) (((A % (long long) p) + (long long) p) % (long long) p);
                B_ = (u64) (((B % (long long) p) + (long long) p) % (long long) p);
                long long a = (p < 2000) ? brute(p) : bsgs(p, &seed);
                for (int t = 0; a == LLONG_MIN && t < 5; t++) { retries++; a = bsgs(p, &seed); }
                if (a == LLONG_MIN) { brutes++; a = brute(p); }
                ap[p - b0] = a;
            }
        }
        for (u64 p = b0; p < b1; p++) {
            if (comp[p]) continue;
            while ((double) p > nextc) { printf("C %.10e %.15Lf %ld\n", nextc, L, npr); k++; nextc = exp(T0 + k * DT); }
            int isbad = 0; for (int i = 0; i < nb; i++) if ((long) p == bad[i]) isbad = 1;
            if (isbad) continue;
            long double a = (long double) ap[p - b0];
            L += log1pl((1.0L - a) / (long double) p); npr++;
        }
    }
    while (nextc <= (double) X) { printf("C %.10e %.15Lf %ld\n", nextc, L, npr); k++; nextc = exp(T0 + k * DT); }
    printf("# retries %ld brute %ld\n", retries, brutes);
    return 0;
}
