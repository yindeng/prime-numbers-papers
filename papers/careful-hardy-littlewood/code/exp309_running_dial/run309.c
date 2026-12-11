/* Exp 309: S(x) = sum_{n<=x} f(n) for completely multiplicative f with f(p) = -e^{i eps_p}, c = 0.5, y0 = 1000:
   L: eps = 0 (lambda);  A: eps = c/log p;  B: eps = c/sqrt(log p);  C: eps = c for p <= y0, else 0;  D: eps = c for p > y0, else 0;
   E: eps = c.  Checkpoints every 4e6.  Usage: ./run309 X  ->  "C x L Are Aim Bre Bim Cre Cim Dre Dim Ere Eim".
   Per n: counts of prime factors <= y0 and > y0, and sums of 1/log p and 1/sqrt(log p) over prime factors (with multiplicity). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <omp.h>
#define Y0 1000
#define CC 0.5
int main(int argc, char **argv) {
    uint64_t X = strtoull(argv[1], 0, 10); const uint64_t S = 4000000ULL; uint64_t nseg = (X + S - 1) / S;
    uint64_t r = (uint64_t)sqrtl((long double)X); while (r * r > X) r--; while ((r + 1) * (r + 1) <= X) r++;
    char *isc = calloc(r + 2, 1); uint32_t *P = malloc(sizeof(uint32_t) * (r + 2)); double *I1 = malloc(sizeof(double) * (r + 2)), *I2 = malloc(sizeof(double) * (r + 2)); int np = 0;
    for (uint64_t i = 2; i <= r; i++) if (!isc[i]) { P[np] = i; I1[np] = 1 / log((double)i); I2[np] = 1 / sqrt(log((double)i)); np++; for (uint64_t k = i * i; k <= r; k += i) isc[k] = 1; }
    double Tc[128], Ts[128]; for (int k = 0; k < 128; k++) { Tc[k] = cos(CC * k); Ts[k] = sin(CC * k); }
    double *SS = calloc(nseg * 11, sizeof(double));
    #pragma omp parallel
    {
        uint64_t *rem = malloc(S * 8); uint8_t *os = malloc(S), *ol = malloc(S); double *ea = malloc(S * 8), *eb = malloc(S * 8);
        #pragma omp for schedule(dynamic)
        for (uint64_t s = 0; s < nseg; s++) {
            uint64_t lo = 1 + s * S, hi = lo + S; if (hi > X + 1) hi = X + 1; uint64_t len = hi - lo;
            for (uint64_t i = 0; i < len; i++) { rem[i] = lo + i; os[i] = ol[i] = 0; ea[i] = eb[i] = 0; }
            for (int q = 0; q < np; q++) {
                uint64_t p = P[q]; int sm = p <= Y0; double a = I1[q], b = I2[q]; uint64_t st = ((lo + p - 1) / p) * p;
                for (uint64_t k = st - lo; k < len; k += p) { do { rem[k] /= p; if (sm) os[k]++; else ol[k]++; ea[k] += a; eb[k] += b; } while (rem[k] % p == 0); }
            }
            double acc[11] = {0};
            for (uint64_t i = 0; i < len; i++) {
                if (rem[i] > 1) { double lr = log((double)rem[i]); if (rem[i] <= Y0) os[i]++; else ol[i]++; ea[i] += 1 / lr; eb[i] += 1 / sqrt(lr); }
                double lam = ((os[i] + ol[i]) & 1) ? -1.0 : 1.0; acc[0] += lam;
                acc[1] += lam * cos(CC * ea[i]); acc[2] += lam * sin(CC * ea[i]);
                acc[3] += lam * cos(CC * eb[i]); acc[4] += lam * sin(CC * eb[i]);
                acc[5] += lam * Tc[os[i]]; acc[6] += lam * Ts[os[i]];
                acc[7] += lam * Tc[ol[i]]; acc[8] += lam * Ts[ol[i]];
                acc[9] += lam * Tc[os[i] + ol[i]]; acc[10] += lam * Ts[os[i] + ol[i]];
            }
            for (int j = 0; j < 11; j++) SS[s * 11 + j] = acc[j];
        }
        free(rem); free(os); free(ol); free(ea); free(eb);
    }
    printf("# run309 X=%llu c=%g y0=%d segment=%llu columns: x L A(re,im) B C D E\n", (unsigned long long)X, CC, Y0, (unsigned long long)S);
    long double cum[11] = {0};
    for (uint64_t s = 0; s < nseg; s++) {
        uint64_t hi = (s + 1) * S; if (hi > X) hi = X; printf("C %llu", (unsigned long long)hi);
        for (int j = 0; j < 11; j++) { cum[j] += SS[s * 11 + j]; printf(" %.6Lf", cum[j]); } printf("\n");
    }
    return 0;
}
