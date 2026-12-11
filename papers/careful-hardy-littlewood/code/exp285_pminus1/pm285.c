/* Exp 285: N = p + h with h built from the factorisation of p - 1.
     SEQ A: h = 2 q, q = largest prime factor of p - 1;   SEQ B: h = tau(p - 1), the number of divisors.
   Factor sieve over m = p - 1 (segmented; primes <= sqrt(X) divided out, the cofactor > 1 is one more prime).
   Buckets: A -> bucket = k = (p - 1)/q if k < 1024, else 1024 (k sets both the residue coupling p = 1 + qk and the
   size of N = p (1 + 2/k), so the correction is applied per k); B -> bucket = tau if tau < 1024, else 1024.
   MODE 0 (design, over primes 100 < p <= X): per bucket, count, sum of plain HL S(h)/ln N, and the residue tables
     (p mod l, h mod l), l = 3, 5, 7.  MODE 1: + count of N prime (Miller-Rabin).
   MODE 2 (random-model population, no primality of p or N): over m with m + 1 having no prime factor <= 1000,
     every STRIDE-th: per bucket, surv = [N has no prime factor <= 100] and hl = prod_{l <= 100} P_HL(l does not
     divide p + h | h) (= 1 if l | h, (l - 2)/(l - 1) otherwise; l = 2: 1 if h even, else 0).
   The a-priori prediction is sum over buckets of (plain HL sum) * (sum surv / sum hl) from MODE 2: the ratio of the
   true joint survival over l <= 100 to the survival HL assumes, which cancels the normalisation.
   MODE 3: as MODE 2 but over the primes p (the same ratio measured on the real population; uses N's small factors,
   a diagnostic only).   Usage: ./pm285 A B MODE STRIDE */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#define SEG (1 << 21)
#define NBK 1025
typedef unsigned __int128 u128;
static uint64_t mulm(uint64_t a, uint64_t b, uint64_t m) { return (u128)a * b % m; }
static uint64_t powm(uint64_t a, uint64_t e, uint64_t m) { uint64_t r = 1; a %= m; while (e) { if (e & 1) r = mulm(r, a, m); a = mulm(a, a, m); e >>= 1; } return r; }
static int isprime(uint64_t n) { static const uint64_t sp[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    if (n < 2) return 0; for (int i = 0; i < 12; i++) { if (n == sp[i]) return 1; if (n % sp[i] == 0) return 0; }
    uint64_t d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) { uint64_t x = powm(sp[i], d, n); if (x == 1 || x == n - 1) continue; int ok = 0;
        for (int r = 1; r < s; r++) { x = mulm(x, x, n); if (x == n - 1) { ok = 1; break; } } if (!ok) return 0; } return 1; }
typedef struct { double n, plain, obs, surv, hl, tab[3][7][7]; } Bk;
static Bk bk[2][NBK];
static int SL[25] = {2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97};
static double C2x2 = 2 * 0.6601618158468695739;
static double Sh(uint64_t h) {   /* pair singular series S(h), h even */
    if (h & 1) return 0; double s = C2x2; uint64_t x = h; while (!(x & 1)) x >>= 1;
    for (uint64_t r = 3; r * r <= x; r += 2) if (x % r == 0) { s *= (r - 1.0) / (r - 2.0); while (x % r == 0) x /= r; }
    if (x > 1) s *= (x - 1.0) / (x - 2.0); return s; }
int main(int argc, char **argv) {
    uint64_t A = strtoull(argv[1], 0, 10), B = strtoull(argv[2], 0, 10); int mode = atoi(argv[3]), stride = atoi(argv[4]);
    uint64_t R = (uint64_t)sqrtl((long double)(B + 1)) + 2; if (R < 1001) R = 1001;
    char *bs = calloc(R + 1, 1); uint32_t *base = malloc(4 * (R + 1)); int nb = 0;
    for (uint64_t i = 2; i <= R; i++) if (!bs[i]) { base[nb++] = i; for (uint64_t j = i * i; j <= R; j += i) bs[j] = 1; }
    int n1000 = 0; while (n1000 < nb && base[n1000] <= 1000) n1000++;   /* bounded (review): R may stop at 1001 */
    uint64_t s0 = A / SEG, s1 = B / SEG;
    #pragma omp parallel
    {
        Bk (*loc)[NBK] = calloc(2 * NBK, sizeof(Bk));
        uint64_t *rem = malloc(8 * (SEG + 1)), *lpf = malloc(8 * (SEG + 1)); uint32_t *tau = malloc(4 * (SEG + 1));
        unsigned char *cmp = malloc(SEG + 2), *rough = malloc(SEG + 2); uint64_t cnt = 0;
        #pragma omp for schedule(dynamic, 1)
        for (uint64_t s = s0; s <= s1; s++) {
            uint64_t lo = s * SEG, hi = lo + SEG;            /* m in [lo, hi); p = m + 1 in [lo+1, hi+1) */
            for (uint64_t i = 0; i < SEG; i++) { rem[i] = lo + i; lpf[i] = 1; tau[i] = 1; }
            memset(cmp, 0, SEG + 2); memset(rough, 1, SEG + 2);
            for (int i = 0; i < nb; i++) { uint64_t r = base[i];
                uint64_t st = ((lo + r - 1) / r) * r; if (st == 0) st = r;   /* m = 0 has no factorisation */
                for (uint64_t m = st; m < hi; m += r) { uint64_t k = m - lo; int v = 0; while (rem[k] % r == 0) { rem[k] /= r; v++; } tau[k] *= v + 1; lpf[k] = r; }
                uint64_t p0 = lo + 1, st2 = ((p0 + r - 1) / r) * r; if (st2 < r * r) st2 = r * r;    /* composite sieve on p */
                for (uint64_t p = st2; p < hi + 1; p += r) cmp[p - p0] = 1;
                if (i < n1000) { uint64_t st3 = ((p0 + r - 1) / r) * r; for (uint64_t p = st3; p < hi + 1; p += r) if (p != r) rough[p - p0] = 0; } }
            for (uint64_t i = 0; i < SEG; i++) if (rem[i] > 1) { tau[i] *= 2; lpf[i] = rem[i]; }
            for (uint64_t k = 0; k < SEG; k++) {
                uint64_t m = lo + k, p = m + 1; if (p <= 100 || p > B || p <= A) continue;
                int isp = !cmp[k];
                if (mode <= 1 || mode == 3) { if (!isp) continue; } else { if (!rough[k] || cnt++ % stride) continue; }
                for (int sq = 0; sq < 2; sq++) {
                    uint64_t h = sq == 0 ? 2 * lpf[k] : tau[k]; uint64_t kk = (p - 1) / lpf[k]; int b = sq == 0 ? (kk < 1024 ? (int)kk : 1024) : (tau[k] < 1024 ? tau[k] : 1024);
                    uint64_t N = p + h; Bk *c = &loc[sq][b];
                    if (mode <= 1) {
                        c->n += 1; c->plain += Sh(h) / log((double)N);
                        for (int t = 0; t < 3; t++) { int l = (int[]){3, 5, 7}[t]; c->tab[t][p % l][h % l] += 1; }
                        if (mode == 1 && (N & 1)) c->obs += isprime(N);
                    } else {
                        int sv = 1; double hp = 1;
                        for (int t = 0; t < 25; t++) { int l = SL[t]; if (N % l == 0) sv = 0;
                            if (l == 2) hp *= (h & 1) ? 0 : 1; else hp *= (h % l == 0) ? 1 : (l - 2.0) / (l - 1.0); }
                        c->n += 1; c->surv += sv; c->hl += hp;
                    }
                }
            }
        }
        #pragma omp critical
        { double *x = (double *)bk, *y = (double *)loc; for (size_t i = 0; i < sizeof(bk) / sizeof(double); i++) x[i] += y[i]; }
        free(loc); free(rem); free(lpf); free(tau); free(cmp); free(rough);
    }
    printf("# A=%llu B=%llu mode=%d stride=%d\n", (unsigned long long)A, (unsigned long long)B, mode, stride);
    for (int sq = 0; sq < 2; sq++) for (int b = 0; b < NBK; b++) { Bk *c = &bk[sq][b]; if (!c->n) continue;
        printf("%s bucket=%d n=%.0f", sq ? "B" : "A", b, c->n);
        if (mode <= 1) { printf(" plain=%.4f", c->plain); if (mode == 1) printf(" obs=%.0f", c->obs);
            printf(" tab="); for (int t = 0; t < 3; t++) { int l = (int[]){3, 5, 7}[t]; for (int i = 0; i < l; i++) for (int j = 0; j < l; j++) printf("%.0f%s", c->tab[t][i][j], (t == 2 && i == l - 1 && j == l - 1) ? "" : ","); } }
        else printf(" surv=%.0f hl=%.6f", c->surv, c->hl);
        printf("\n"); }
    return 0;
}
