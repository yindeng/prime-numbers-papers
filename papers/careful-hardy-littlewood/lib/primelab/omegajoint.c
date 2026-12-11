/* primelab omegajoint (moved unchanged from exp294 joint294.c; only this origin note and the include path are new).
   Joint histograms N_h(a, b) = #{n in sub-window : Omega(n) = a, Omega(n+h) = b} on a window [x0, x0+B),
   split into NSUB equal sub-windows, for the lags given.  Omega from lib/primelab/omegaseg.h.
   Usage: omegajoint x0 B NSUB h1,h2,...   Output lines: "H h sub a b count" (nonzero cells), and "M sub a count"
   (one-point histogram of Omega(n) on the sub-window). */
#include <stdio.h>
#include <string.h>
#include "omegaseg.h"
#define KM 64
int main(int argc, char **argv) {
    if (argc != 5) { fprintf(stderr, "usage: omegajoint x0 B NSUB h1,h2,...\n"); return 1; }
    uint64_t x0 = strtoull(argv[1], 0, 10), B = strtoull(argv[2], 0, 10); int NS = atoi(argv[3]);
    int H[512], nh = 0; char *tok = strtok(argv[4], ","); while (tok && nh < 512) { H[nh++] = atoi(tok); tok = strtok(NULL, ","); }
    int hmax = 0; for (int i = 0; i < nh; i++) if (H[i] > hmax) hmax = H[i];
    uint32_t *P; int np = omegaseg_primes(x0 + B + hmax, &P); uint8_t *O = malloc(B + hmax);
    omegaseg_window(x0, B + hmax, O, P, np);
    uint64_t sub = B / NS;
    int64_t *Hc = calloc((size_t)nh * NS * KM * KM, sizeof(int64_t)); int64_t *M = calloc((size_t)NS * KM, sizeof(int64_t));
    for (int s = 0; s < NS; s++) for (uint64_t i = s * sub; i < (s + 1) * sub; i++) M[s * KM + O[i]]++;
    #pragma omp parallel for schedule(dynamic) collapse(2)
    for (int j = 0; j < nh; j++) for (int s = 0; s < NS; s++) {
        int64_t *T = Hc + ((size_t)j * NS + s) * KM * KM; int h = H[j];
        for (uint64_t i = s * sub; i < (s + 1) * sub; i++) T[O[i] * KM + O[i + h]]++;
    }
    printf("# joint294 x0=%llu B=%llu NSUB=%d sub=%llu lags=%d\n", (unsigned long long)x0, (unsigned long long)B, NS, (unsigned long long)sub, nh);
    for (int s = 0; s < NS; s++) for (int a = 0; a < KM; a++) if (M[s * KM + a]) printf("M %d %d %lld\n", s, a, (long long)M[s * KM + a]);
    for (int j = 0; j < nh; j++) for (int s = 0; s < NS; s++) for (int a = 0; a < KM; a++) for (int b = 0; b < KM; b++) {
        int64_t v = Hc[((size_t)j * NS + s) * KM * KM + a * KM + b]; if (v) printf("H %d %d %d %d %lld\n", H[j], s, a, b, (long long)v); }
    return 0;
}
