/* Exp 280: is p + w(p) prime as often as Hardy-Littlewood predicts, for a wave shift?
   Sequence A: w(p) = 2*round(5 sin p).  Sequence B (control): w(p) = 2*round(5 sin(2 pi phi p)), phi = (sqrt5-1)/2.
   Primes 100 < p <= X with w(p) != 0.  Per prime, two models for P(p + w prime):
     plain: S(w)/ln(p+w),  S(w) = 2 C2 prod_{odd l | w} (l-1)/(l-2);
     cond:  prod_{l <= 100} [l does not divide p+w] l/(l-1) * T / ln(p+w),  T = prod_{l > 100} l(l-2)/(l-1)^2
            (p's actual residues; its average over residues is S(w)).
   Per decade (10^k, 10^{k+1}]: number of primes used, sums of both models and of q(1-q), chi^2 of (p mod l, w mod l)
   for l = 3, 5, 7, 71, and (MODE 1 only) the observed count of p + w prime.
   MODE 0 = design: no primality test of p + w is made.  Usage: ./wave280 X MODE */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#define SEG (1 << 24)
#define ND 11
static const int L4[4] = {3, 5, 7, 71};
typedef struct { double n, plain, cond, vplain, vcond, vres, obs; double tab[4][71][71]; } Bin;
static Bin bins[2][ND];
int main(int argc, char **argv) {
    uint64_t X = strtoull(argv[1], 0, 10); int mode = atoi(argv[2]);
    uint64_t top = X + 16, R = (uint64_t)sqrtl((long double)top) + 1;
    char *bs = calloc(R + 1, 1); int nb = 0; uint32_t *base = malloc(sizeof(uint32_t) * (R + 1));
    for (uint64_t i = 2; i <= R; i++) if (!bs[i]) { base[nb++] = i; for (uint64_t j = i * i; j <= R; j += i) bs[j] = 1; }
    int sp[30], ns = 0; for (int i = 0; i < nb && base[i] <= 100; i++) sp[ns++] = base[i];
    double T = 1; for (int i = 0; i < nb; i++) if (base[i] > 100) T *= (double)base[i] * (base[i] - 2) / ((double)(base[i] - 1) * (base[i] - 1));
    { /* extend the tail product to 2e7 with a simple sieve, remainder ~ 1/(L ln L) */
      uint64_t M = 20000000; char *c = calloc(M + 1, 1);
      for (uint64_t i = 2; i * i <= M; i++) if (!c[i]) for (uint64_t j = i * i; j <= M; j += i) c[j] = 1;
      for (uint64_t i = R + 1; i <= M; i++) if (!c[i]) T *= (double)i * (i - 2) / ((double)(i - 1) * (i - 1));
      T *= 1 - 1.0 / (M * log((double)M)); free(c); }
    const double C2x2 = 2 * 0.6601618158468695739;
    const long double phi = (sqrtl(5.0L) - 1) / 2;
    uint64_t nseg = (top + SEG - 1) / SEG;
    #pragma omp parallel
    {
        Bin (*loc)[ND] = calloc(2 * ND, sizeof(Bin));
        unsigned char *s = malloc(SEG + 64);
        #pragma omp for schedule(dynamic, 1)
        for (uint64_t g = 0; g < nseg; g++) {
            int64_t lo = (int64_t)(g * SEG) - 32, hi = (int64_t)((g + 1) * SEG) + 32;   /* sieve [lo, hi) */
            if (lo < 0) lo = 0;
            uint64_t len = hi - lo; memset(s, 1, len);
            for (uint64_t i = lo; i < 2 && i < (uint64_t)hi; i++) s[i - lo] = 0;
            for (int i = 0; i < nb; i++) { uint64_t q = base[i], st = q * q; if (st >= (uint64_t)hi) break;
                if (st < (uint64_t)lo) st = ((lo + q - 1) / q) * q; for (uint64_t j = st; j < (uint64_t)hi; j += q) s[j - lo] = 0; }
            uint64_t a = g * SEG, b = (g + 1) * SEG; if (a < 101) a = 101; if (b > X + 1) b = X + 1;
            for (uint64_t p = a; p < b; p++) {
                if (!s[p - lo]) continue;
                int d = (int)floor(log10((double)p - 0.5));
                for (int sq = 0; sq < 2; sq++) {
                    double sn;
                    if (sq == 0) sn = sin((double)p);
                    else { long double f = p * phi; f -= floorl(f); sn = (double)sinl(2 * 3.14159265358979323846264338327950288L * f); }
                    int w = 2 * (int)lround(5 * sn);
                    if (w == 0) continue;
                    Bin *B = &loc[sq][d];
                    double lg = log((double)(p + w)), S = C2x2; int aw = abs(w);
                    for (int l = 3; l <= aw; l += 2) if (aw % l == 0) { int pr = 1; for (int t = 3; t * t <= l; t += 2) if (l % t == 0) pr = 0; if (pr) S *= (l - 1.0) / (l - 2.0); }
                    double qp = S / lg, cf = T / lg;
                    { /* variance of the cond factor over p's residues (uniform, independent), given w: the null spread of cond - plain */
                      double m = 1, m2 = 1; for (int i = 0; i < ns; i++) { int l = sp[i]; double f = (double)l / (l - 1), pz = (aw % l == 0) ? 1.0 : (l - 2.0) / (l - 1.0);
                          m *= f * pz; m2 *= f * f * pz; }
                      B->vres += (m2 - m * m) * (T / lg) * (T / lg); }
                    for (int i = 0; i < ns; i++) { int l = sp[i]; if ((int)(((int64_t)(p % l) + w + 10 * l) % l) == 0) { cf = 0; break; } cf *= (double)l / (l - 1); }
                    B->n += 1; B->plain += qp; B->cond += cf; B->vplain += qp * (1 - qp); B->vcond += cf * (1 - cf);
                    for (int i = 0; i < 4; i++) { int l = L4[i]; B->tab[i][p % l][((w % l) + l) % l] += 1; }
                    if (mode == 1 && s[p + w - lo]) B->obs += 1;
                }
            }
        }
        #pragma omp critical
        { double *dst = (double *)bins, *src = (double *)loc; for (size_t i = 0; i < sizeof(bins) / sizeof(double); i++) dst[i] += src[i]; }
        free(loc); free(s);
    }
    printf("# X=%llu mode=%d T=%.12f\n", (unsigned long long)X, mode, T);
    for (int sq = 0; sq < 2; sq++) for (int d = 2; d < ND; d++) {
        Bin *B = &bins[sq][d]; if (B->n == 0) continue;
        printf("%s dec=1e%d n=%.0f plain=%.3f cond=%.3f vplain=%.3f vcond=%.3f vres=%.3f", sq ? "B" : "A", d, B->n, B->plain, B->cond, B->vplain, B->vcond, B->vres);
        if (mode == 1) printf(" obs=%.0f", B->obs);
        for (int i = 0; i < 4; i++) { int l = L4[i]; double rs[71] = {0}, cs[71] = {0}, tot = 0, chi = 0; int nr = 0, nc = 0;
            for (int r = 0; r < l; r++) for (int c = 0; c < l; c++) { rs[r] += B->tab[i][r][c]; cs[c] += B->tab[i][r][c]; tot += B->tab[i][r][c]; }
            for (int r = 0; r < l; r++) nr += rs[r] > 0; for (int c = 0; c < l; c++) nc += cs[c] > 0;
            for (int r = 0; r < l; r++) for (int c = 0; c < l; c++) if (rs[r] > 0 && cs[c] > 0) { double e = rs[r] * cs[c] / tot; chi += (B->tab[i][r][c] - e) * (B->tab[i][r][c] - e) / e; }
            printf(" chi%d=%.1f/%d", l, chi, (nr - 1) * (nc - 1)); }
        printf("\n");
    }
    return 0;
}
