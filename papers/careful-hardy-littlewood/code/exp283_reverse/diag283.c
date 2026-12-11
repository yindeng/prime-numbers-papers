/* Exp 283 (post hoc diagnosis, after the failed P2).  Does survival past many larger primes correlate through the
   digit structure of N = p + rev(p)?  For sampled primes p of a class (every STRIDE-th): s0 = share of N free of the
   primes <= 1000 and the 31 listed short-cycle primes; sB = share also free of all primes in (1000, B].  The same two
   shares for generic integers M (uniform pseudo-random in [Nmin, Nmax] of the class, same filter).
   Correction = (sB/s0 for N) / (sB/s0 for M): the factor M2j/M3j are missing if the joint survival past 1000 differs
   from that of generic integers.  No primality test of N.  Usage: ./diag283 A B STRIDE BMAX */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#define MAXD 20   /* digit lengths 1..19 (all 64-bit p); the first version had 13 slots, too few for 13-digit p (review) */
#include <omp.h>
#define SEG (1 << 24)
static const uint32_t listed[31] = {1409,1933,2161,2531,2689,3541,4013,4093,4649,8779,9091,9901,21649,27961,52579,69857,333667,459691,513239,909091,1676321,2071723,2906161,5882353,10838689,99990001,121499449,265371653,1052788969,1056689261,1058313049};
static uint32_t *SP; static int nsp, nsmall;   /* primes <= BMAX; nsmall = count <= 1000 */
static int filt(uint64_t n) { for (int i = 0; i < nsmall; i++) if (n % SP[i] == 0) return 0; for (int i = 0; i < 31; i++) if (n % listed[i] == 0) return 0; return 1; }
static int pastB(uint64_t n) { for (int i = nsmall; i < nsp; i++) if (n % SP[i] == 0) return 0; return 1; }
typedef struct { double samp, s0, sB, g, g0, gB; uint64_t nmin, nmax; } C;
static C cl[MAXD][10];
int main(int argc, char **argv) {
    uint64_t A = strtoull(argv[1], 0, 10), Bn = strtoull(argv[2], 0, 10); int stride = atoi(argv[3]); uint32_t BMAX = atoi(argv[4]);
    uint64_t R = (uint64_t)sqrtl((long double)Bn) + 1, RM = R > BMAX ? R : BMAX; char *bs = calloc(RM + 1, 1);
    uint32_t *base = malloc(sizeof(uint32_t) * (RM + 1)); int nb = 0;
    for (uint64_t i = 2; i <= RM; i++) if (!bs[i]) { base[nb++] = i; for (uint64_t j = i * i; j <= RM; j += i) bs[j] = 1; }
    SP = base; nsp = 0; while (nsp < nb && base[nsp] <= BMAX) nsp++; nsmall = 0; while (base[nsmall] <= 1000) nsmall++;
    for (int D = 0; D < MAXD; D++) for (int d = 0; d < 10; d++) { cl[D][d].nmin = UINT64_MAX; }
    uint64_t s0g = A / SEG, s1g = Bn / SEG;
    #pragma omp parallel
    {
        C (*loc)[10] = calloc(MAXD * 10, sizeof(C)); for (int D = 0; D < MAXD; D++) for (int d = 0; d < 10; d++) loc[D][d].nmin = UINT64_MAX;
        unsigned char *cmp = malloc(SEG); uint64_t cnt[MAXD][10] = {{0}}, rng = 88172645463325252ULL;
        #pragma omp for schedule(dynamic, 1)
        for (uint64_t s = s0g; s <= s1g; s++) {
            uint64_t lo = s * SEG, hi = lo + SEG; memset(cmp, 0, SEG); rng ^= s * 0x9E3779B97F4A7C15ULL;
            for (uint64_t i = lo; i < 2 && i < hi; i++) cmp[i - lo] = 1;
            for (int i = 0; i < nb && (uint64_t)base[i] * base[i] < hi; i++) { uint64_t q = base[i], st = q * q; if (st < lo) st = ((lo + q - 1) / q) * q; for (uint64_t j = st; j < hi; j += q) cmp[j - lo] = 1; }
            uint64_t a = lo > A ? lo : A + 1, b = hi; if (b > Bn + 1) b = Bn + 1;
            for (uint64_t p = a; p < b; p++) {
                if (cmp[p - lo]) continue;
                uint64_t r = 0, t = p; int D = 0, d1 = 0; while (t) { d1 = t % 10; r = r * 10 + d1; t /= 10; D++; }
                if (D >= MAXD) { fprintf(stderr, "digit length %d not supported\n", D); exit(1); }
                if (!(D & 1) || (d1 & 1)) continue;
                if (cnt[D][d1]++ % stride) continue;
                uint64_t N = p + r; C *c = &loc[D][d1]; if (N < c->nmin) c->nmin = N; if (N > c->nmax) c->nmax = N;
                c->samp += 1; if (filt(N)) { c->s0 += 1; if (pastB(N)) c->sB += 1; }
            }
        }
        #pragma omp critical
        for (int D = 0; D < MAXD; D++) for (int d = 0; d < 10; d++) { C *x = &cl[D][d], *y = &loc[D][d];
            x->samp += y->samp; x->s0 += y->s0; x->sB += y->sB; if (y->nmin < x->nmin) x->nmin = y->nmin; if (y->nmax > x->nmax) x->nmax = y->nmax; }
        free(loc); free(cmp);
    }
    /* generic integers: same count, uniform odd integers in [nmin, nmax] coprime to 2 and 3 and 5 and 11 like N */
    for (int D = 0; D < MAXD; D++) for (int d = 0; d < 10; d++) { C *c = &cl[D][d]; if (!c->samp) continue;
        double g = 0, g0 = 0, gB = 0;
        #pragma omp parallel reduction(+:g,g0,gB)
        { uint64_t x = 0x2545F4914F6CDD1DULL ^ ((uint64_t)D << 32 | d) ^ (uint64_t)omp_get_thread_num() * 0x9E37ULL; int nt = omp_get_num_threads();
          for (double k = 0; k < c->samp / nt; k++) { x ^= x << 13; x ^= x >> 7; x ^= x << 17;
              uint64_t M = c->nmin + x % (c->nmax - c->nmin + 1); g += 1; if (filt(M)) { g0 += 1; if (pastB(M)) gB += 1; } } }
        c->g = g; c->g0 = g0; c->gB = gB;
        double corr = (c->sB / c->s0) / (gB / g0), se = corr * sqrt(1 / c->sB - 1 / c->s0 + 1 / gB - 1 / g0);
        printf("D=%d d1=%d samp=%.0f N:[%.3e,%.3e] s0=%.5f sB/s0=%.5f  generic: s0=%.5f sB/s0=%.5f  correction=%+.3f%% (se %.3f%%)\n",
               D, d, c->samp, (double)c->nmin, (double)c->nmax, c->s0 / c->samp, c->sB / c->s0, g0 / g, gB / g0, 100 * (corr - 1), 100 * se); }
    return 0;
}
