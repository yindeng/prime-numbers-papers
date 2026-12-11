/* ksum.c -- exact evaluation of the exponential sums of Lemma K0 / Lemma K.
 *
 * Build:  gcc -O2 -shared -fPIC -o libksum.so ksum.c -lm
 *
 * All moduli are < 2^31, so every product fits in int64_t.
 */
#include <math.h>
#include <stdint.h>

#define TWO_PI 6.283185307179586476925286766559

/* inverse of x modulo q (q >= 1).  Returns -1 if gcd(x, q) != 1.
 * For q == 1 every x is coprime to q and the inverse is 0.            */
static inline int64_t inv_mod(int64_t x, int64_t q)
{
    if (q == 1) return 0;
    x %= q;
    if (x < 0) x += q;
    int64_t r0 = q, r1 = x, s0 = 0, s1 = 1;
    while (r1 != 0) {
        int64_t t = r0 / r1;
        int64_t r2 = r0 - t * r1; r0 = r1; r1 = r2;
        int64_t s2 = s0 - t * s1; s0 = s1; s1 = s2;
    }
    if (r0 != 1) return -1;
    if (s0 < 0) s0 += q;
    return s0;
}

static inline int64_t mod(int64_t x, int64_t q)
{
    x %= q;
    if (x < 0) x += q;
    return x;
}

/* Prefix sums of F(n) = 1_{(n,q)=1} 1_{n == s (mod r)} e(a nbar / q) for
 * n = lo, lo+1, ..., lo+M-1.   pre[0] = 0, pre[k] = sum of the first k terms.
 * (r = 1 means no congruence condition.)  Kahan summation is used.          */
void ksum_prefix(int64_t q, int64_t a, int64_t lo, int64_t M,
                 int64_t r, int64_t s, double *pre_re, double *pre_im)
{
    double sr = 0.0, si = 0.0, cr = 0.0, ci = 0.0;
    a = mod(a, q);
    s = mod(s, r);
    pre_re[0] = 0.0; pre_im[0] = 0.0;
    for (int64_t k = 0; k < M; k++) {
        int64_t n = lo + k;
        if (r == 1 || mod(n, r) == s) {
            int64_t nb = inv_mod(n, q);
            if (nb >= 0) {
                double ang = TWO_PI * (double)((a * nb) % q) / (double)q;
                double y, t;
                y = cos(ang) - cr; t = sr + y; cr = (t - sr) - y; sr = t;
                y = sin(ang) - ci; t = si + y; ci = (t - si) - y; si = t;
            }
        }
        pre_re[k + 1] = sr; pre_im[k + 1] = si;
    }
}

/* Same sum, only the total. */
void ksum(int64_t q, int64_t a, int64_t lo, int64_t M,
          int64_t r, int64_t s, double *re, double *im)
{
    double sr = 0.0, si = 0.0, cr = 0.0, ci = 0.0;
    a = mod(a, q);
    s = mod(s, r);
    for (int64_t k = 0; k < M; k++) {
        int64_t n = lo + k;
        if (r == 1 || mod(n, r) == s) {
            int64_t nb = inv_mod(n, q);
            if (nb >= 0) {
                double ang = TWO_PI * (double)((a * nb) % q) / (double)q;
                double y, t;
                y = cos(ang) - cr; t = sr + y; cr = (t - sr) - y; sr = t;
                y = sin(ang) - ci; t = si + y; ci = (t - si) - y; si = t;
            }
        }
    }
    *re = sr; *im = si;
}

/* General class of sums (Lemma D / Lemma K):
 *   T = sum_{m = lo}^{lo+M-1, (prod_i (m + t_i), Q) = 1}
 *            e( a * sum_i eps_i * inverse(m + t_i mod Q) / Q ).
 * D shifts t[0..D-1] with signs eps[0..D-1] in {+1,-1}.                    */
void gsum(int64_t Q, int64_t a, int64_t lo, int64_t M, int D,
          const int64_t *t, const int32_t *eps, double *re, double *im)
{
    double sr = 0.0, si = 0.0, cr = 0.0, ci = 0.0;
    a = mod(a, Q);
    for (int64_t k = 0; k < M; k++) {
        int64_t m = lo + k;
        int64_t R = 0;
        int ok = 1;
        for (int i = 0; i < D; i++) {
            int64_t v = inv_mod(m + t[i], Q);
            if (v < 0) { ok = 0; break; }
            R += eps[i] * v;
        }
        if (!ok) continue;
        R = mod(R, Q);
        double ang = TWO_PI * (double)((a * R) % Q) / (double)Q;
        double y, tt;
        y = cos(ang) - cr; tt = sr + y; cr = (tt - sr) - y; sr = tt;
        y = sin(ang) - ci; tt = si + y; ci = (tt - si) - y; si = tt;
    }
    *re = sr; *im = si;
}
