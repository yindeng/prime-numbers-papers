// ssum.c -- prefix sums of singular-series ratios and of their cusp models.
//
//   ssum s N d1 d2 ... dk        s_D(h) = S(D u (D+h)) / S(D)^2,  h = 1..N   (h in D-D skipped)
//   ssum f N h0 d1 d2 ... dk     f_{h0}(n) = prod_p [ g_p if p|n, else (p-g_p)/(p-1) ],  g_p = gamma_p(h0)
//
// Output (text): header lines starting with '#', then
//   V h value          for h = 1..256 (value WITHOUT the tail factor beyond Y)
//   P x S0 S1          prefix sums  S0 = sum_{h<=x} (v-1),  S1 = sum_{h<=x} h (v-1)  at record points
// The product over primes is taken for p <= Y = 8N; the factor from p > Y is applied in Python.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#define PS 128            /* primes below PS are handled by full tables */
#define MAXK 8
#define MAXDD 64

static int D[MAXK], k;
static int DD[MAXDD], MM[MAXDD], ndd;   /* D-D and multiplicities m(h0)=|D n (D+h0)| */
static int diam;

static int nu_set(int p, const int *set, int n) {
    static char seen[PS];
    int c = 0; memset(seen, 0, p);
    for (int i = 0; i < n; i++) { int r = ((set[i] % p) + p) % p; if (!seen[r]) { seen[r] = 1; c++; } }
    return c;
}
/* gamma_p(c) for small p by brute force */
static double gamma_small(int p, long c) {
    int set[2 * MAXK]; for (int i = 0; i < k; i++) { set[i] = D[i]; set[k + i] = (int)(((D[i] + c) % p + p) % p); }
    int nd = nu_set(p, D, k), ne = nu_set(p, set, 2 * k);
    double den = 1.0 - (double)nd / p;
    return (1.0 - (double)ne / p) / (den * den);
}
static int mult(long h0) { for (int i = 0; i < ndd; i++) if (DD[i] == h0) return MM[i]; return 0; }

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage\n"); return 1; }
    char mode = argv[1][0];
    uint64_t N = strtoull(argv[2], 0, 10);
    int ai = 3; long h0 = 0;
    if (mode == 'f') h0 = atol(argv[ai++]);
    k = argc - ai; for (int i = 0; i < k; i++) D[i] = atoi(argv[ai + i]);
    diam = 0; ndd = 0;
    for (int i = 0; i < k; i++) for (int j = 0; j < k; j++) {
        int d = D[i] - D[j]; if (abs(d) > diam) diam = abs(d);
        int f = -1; for (int t = 0; t < ndd; t++) if (DD[t] == d) f = t;
        if (f < 0) { DD[ndd] = d; MM[ndd] = 1; ndd++; } else MM[f]++;
    }
    if (2 * diam + 2 >= PS) { fprintf(stderr, "diameter too large\n"); return 1; }
    int DM = diam + 2;
    uint64_t NN = N + DM + 1;              /* array covers 1..NN */
    uint64_t Y = 2 * N;

    /* primes up to sqrt(Y) for the segmented prime sieve */
    uint32_t rt = (uint32_t)sqrt((double)Y) + 2;
    char *sm = calloc(rt + 1, 1); uint32_t *bp = malloc(sizeof(uint32_t) * (rt / 2 + 16)); int nbp = 0;
    for (uint32_t i = 2; i <= rt; i++) if (!sm[i]) { bp[nbp++] = i; for (uint64_t j = (uint64_t)i * i; j <= rt; j += i) sm[j] = 1; }
    /* list of primes <= NN, and constant = product of 'generic' factors over PS <= p <= Y */
    size_t cap = (size_t)(1.3 * NN / log((double)NN)) + 1000; uint32_t *pr = malloc(sizeof(uint32_t) * cap); size_t np = 0;
    long double logC = 0.0L;
    int m0 = (mode == 'f') ? mult(h0) : 0;
    const uint64_t SEG = 1 << 22; char *sv = malloc(SEG);
    for (uint64_t lo = 0; lo <= Y; lo += SEG) {
        uint64_t hi = lo + SEG; if (hi > Y + 1) hi = Y + 1;
        memset(sv, 0, SEG);
        for (int i = 0; i < nbp; i++) { uint64_t p = bp[i]; if (p * p >= hi) break;
            uint64_t st = (lo + p - 1) / p * p; if (st < p * p) st = p * p; for (uint64_t j = st; j < hi; j += p) sv[j - lo] = 1; }
        for (uint64_t n = (lo < 2 ? 2 : lo); n < hi; n++) if (!sv[n - lo]) {
            if (n <= NN) { if (np >= cap) { fprintf(stderr, "cap\n"); return 1; } pr[np++] = (uint32_t)n; }
            if (n >= PS) {
                double p = (double)n, kk = k;
                if (mode == 's') logC += (long double)(log1p(-2 * kk / p) - 2 * log1p(-kk / p));
                else { double g = (1 - (2 * kk - m0) / p) / ((1 - kk / p) * (1 - kk / p)); logC += (long double)log1p(-(g - 1) / (p - 1)); }
            }
        }
    }
    free(sv);
    double C = (double)expl(logC);
    printf("# mode %c N %llu Y %llu k %d diam %d h0 %ld m0 %d nprimes %zu\n", mode, (unsigned long long)N, (unsigned long long)Y, k, diam, h0, m0, np);
    printf("# logC %.20Lg\n", logC);

    /* record points */
    int nH = 0; uint64_t Hs[400];
    for (int j = 80;; j++) { uint64_t H = (uint64_t)floor(pow(2.0, j / 8.0) + 0.5); if (H > N) break; Hs[nH++] = H; }
    size_t nrec = (size_t)nH * (2 * DM + 1) + 600; uint64_t *rec = malloc(sizeof(uint64_t) * nrec); size_t nr = 0;
    for (uint64_t x = 1; x <= 512; x++) rec[nr++] = x;
    for (int j = 0; j < nH; j++) for (int d = -DM; d <= DM; d++) { uint64_t x = Hs[j] + d; if (x > rec[nr - 1] && x <= NN) rec[nr++] = x; }
    size_t ir = 0;

    /* small-prime tables */
    int nsm = 0; int smp[64]; double *tab[64];
    for (size_t i = 0; i < np && pr[i] < PS; i++) {
        int p = pr[i]; smp[nsm] = p; tab[nsm] = malloc(sizeof(double) * p);
        if (mode == 's') for (int c = 0; c < p; c++) tab[nsm][c] = gamma_small(p, c);
        else { double g = gamma_small(p, h0); tab[nsm][0] = g; for (int c = 1; c < p; c++) tab[nsm][c] = (p - g) / (p - 1.0); }
        nsm++;
    }
    size_t ipl = 0; while (ipl < np && pr[ipl] < PS) ipl++;
    double gen[64]; double Csm = 1.0;
    for (int t = 0; t < nsm; t++) { int p = smp[t]; gen[t] = 1.0;
        if (p >= 11) {                               /* most frequent table value */
            int best = 0; for (int c = 0; c < p; c++) { int cnt = 0; for (int e = 0; e < p; e++) if (tab[t][e] == tab[t][c]) cnt++;
                if (cnt > best) { best = cnt; gen[t] = tab[t][c]; } }
            if (gen[t] == 0.0) { fprintf(stderr, "zero generic value at p=%d\n", p); return 1; }
            Csm *= gen[t]; } }
    C *= Csm;

    const uint64_t L = 1 << 27; double *a = malloc(sizeof(double) * L);
    long double S0 = 0, S1 = 0;
    for (uint64_t lo = 1; lo <= NN; lo += L) {
        uint64_t hi = lo + L; if (hi > NN + 1) hi = NN + 1; uint64_t len = hi - lo;
        for (uint64_t i = 0; i < len; i++) a[i] = C;
        for (int t = 0; t < nsm; t++) { int p = smp[t]; double *T = tab[t];
            if (p < 11) { int c = (int)(lo % p);
                for (uint64_t i = 0; i < len; i++) { a[i] *= T[c]; if (++c == p) c = 0; } }
            else {                                  /* generic value folded into Csm; step through the special classes */
                double g = gen[t];
                for (int c = 0; c < p; c++) if (T[c] != g) { double r = T[c] / g;
                    uint64_t st = lo + ((uint64_t)c + p - lo % p) % p;
                    for (uint64_t h = st; h < hi; h += p) a[h - lo] *= r; } } }
        for (size_t t = ipl; t < np; t++) {
            uint64_t p = pr[t];
            if (mode == 's') {
                for (int q = 0; q < ndd; q++) {
                    double r = 1.0 + (double)MM[q] / ((double)p - 2.0 * k);
                    int64_t c = ((DD[q] % (int64_t)p) + (int64_t)p) % (int64_t)p;      /* h == c mod p */
                    uint64_t st = lo + ((uint64_t)c + p - lo % p) % p;
                    for (uint64_t h = st; h < hi; h += p) a[h - lo] *= r;
                }
            } else {
                double kk = k, g = (1 - (2 * kk - m0) / p) / ((1 - kk / p) * (1 - kk / p));
                double r = g * (p - 1.0) / (p - g);
                uint64_t st = (lo + p - 1) / p * p;
                for (uint64_t h = st; h < hi; h += p) a[h - lo] *= r;
            }
        }
        for (uint64_t i = 0; i < len; i++) {
            uint64_t h = lo + i; double v = a[i];
            int skip = 0;
            if (mode == 's' && h <= (uint64_t)diam) for (int q = 0; q < ndd; q++) if ((int64_t)h == DD[q]) skip = 1;
            if (h <= 256) printf("V %llu %.17g %d\n", (unsigned long long)h, v, skip);
            if (!skip) { long double e = (long double)v - 1.0L; S0 += e; S1 += e * (long double)h; }
            if (ir < nr && rec[ir] == h) { printf("P %llu %.20Lg %.20Lg\n", (unsigned long long)h, S0, S1); ir++; }
        }
    }
    return 0;
}
