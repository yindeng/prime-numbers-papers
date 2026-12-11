/* Exp 310: S(x) = sum_{n<=x} f(n), completely multiplicative, |f(p)| = 1:
   L lambda;  T f(n) = lambda(n) n^{i} (t = 1);  Q f(p) = -e^{2 pi i frac(p sqrt2)};  S f(p) = -e^{i sgn}, sgn = +1 if frac(p sqrt3) < 1/2 else -1;
   E f(p) = -e^{i}.  Checkpoints every 4e6.  Usage: ./run310 X -> "C x L Tre Tim Qre Qim Sre Sim Ere Eim". */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <omp.h>
static long double S2, S3;
int main(int argc, char **argv) {
    uint64_t X = strtoull(argv[1], 0, 10); const uint64_t SG = 4000000ULL; uint64_t nseg = (X + SG - 1) / SG; S2 = sqrtl(2.0L); S3 = sqrtl(3.0L);
    uint64_t r = (uint64_t)sqrtl((long double)X); while (r * r > X) r--; while ((r + 1) * (r + 1) <= X) r++;
    char *isc = calloc(r + 2, 1); uint32_t *P = malloc(4 * (r + 2)); double *PQ = malloc(8 * (r + 2)); int8_t *PS = malloc(r + 2); int np = 0;
    for (uint64_t i = 2; i <= r; i++) if (!isc[i]) { P[np] = i; PQ[np] = 2 * M_PI * (double)fmodl(i * S2, 1.0L); PS[np] = fmodl(i * S3, 1.0L) < 0.5L ? 1 : -1; np++; for (uint64_t k = i * i; k <= r; k += i) isc[k] = 1; }
    double Ec[160], Es[160]; for (int k = 0; k < 160; k++) { Ec[k] = cos((double)(k - 80)); Es[k] = sin((double)(k - 80)); }
    double *SS = calloc(nseg * 9, sizeof(double));
    #pragma omp parallel
    {
        uint64_t *rem = malloc(SG * 8); uint8_t *om = malloc(SG); int8_t *sd = malloc(SG); double *ph = malloc(SG * 8);
        #pragma omp for schedule(dynamic)
        for (uint64_t s = 0; s < nseg; s++) {
            uint64_t lo = 1 + s * SG, hi = lo + SG; if (hi > X + 1) hi = X + 1; uint64_t len = hi - lo;
            for (uint64_t i = 0; i < len; i++) { rem[i] = lo + i; om[i] = 0; sd[i] = 0; ph[i] = 0; }
            for (int q = 0; q < np; q++) {
                uint64_t p = P[q]; double a = PQ[q]; int8_t b = PS[q]; uint64_t st = ((lo + p - 1) / p) * p;
                for (uint64_t k = st - lo; k < len; k += p) { do { rem[k] /= p; om[k]++; sd[k] += b; ph[k] += a; } while (rem[k] % p == 0); }
            }
            double acc[9] = {0};
            for (uint64_t i = 0; i < len; i++) {
                if (rem[i] > 1) { uint64_t q = rem[i]; om[i]++; sd[i] += fmodl(q * S3, 1.0L) < 0.5L ? 1 : -1; ph[i] += 2 * M_PI * (double)fmodl(q * S2, 1.0L); }
                double lam = (om[i] & 1) ? -1.0 : 1.0, ln = log((double)(lo + i));
                acc[0] += lam; acc[1] += lam * cos(ln); acc[2] += lam * sin(ln);
                acc[3] += lam * cos(ph[i]); acc[4] += lam * sin(ph[i]);
                acc[5] += lam * Ec[sd[i] + 80]; acc[6] += lam * Es[sd[i] + 80];
                acc[7] += lam * Ec[om[i] + 80]; acc[8] += lam * Es[om[i] + 80];
            }
            for (int j = 0; j < 9; j++) SS[s * 9 + j] = acc[j];
        }
        free(rem); free(om); free(sd); free(ph);
    }
    printf("# run310 X=%llu segment=%llu columns: x L T(re,im) Q S E\n", (unsigned long long)X, (unsigned long long)SG);
    long double cum[9] = {0};
    for (uint64_t s = 0; s < nseg; s++) { uint64_t hi = (s + 1) * SG; if (hi > X) hi = X; printf("C %llu", (unsigned long long)hi);
        for (int j = 0; j < 9; j++) { cum[j] += SS[s * 9 + j]; printf(" %.6Lf", cum[j]); } printf("\n"); }
    return 0;
}
