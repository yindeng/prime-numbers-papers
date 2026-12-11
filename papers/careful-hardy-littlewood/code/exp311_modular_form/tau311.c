/* Exp 311: tau(n) for 1 <= n <= L = 2^23 from Delta/q = prod (1-q^n)^24 = (sum_k (-1)^k (2k+1) q^{k(k+1)/2})^8 (Jacobi),
   computed modulo 5 NTT primes (three squarings, length 2^24) and combined by Garner/CRT in long double (|tau| < 1e41 << M/2).
   Writes a(n) = tau(n)/n^{11/2} as doubles to a311.bin (index n = 1..L at offset n-1) and prints checks.  Usage: ./tau311 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#define LOGN 24
#define NN (1u << LOGN)
#define L (1u << 23)
static const uint64_t PR[5] = {167772161ULL, 469762049ULL, 754974721ULL, 1811939329ULL, 2013265921ULL};
static const uint64_t G[5] = {3, 3, 11, 13, 31};
static uint64_t pw(uint64_t b, uint64_t e, uint64_t m) { uint64_t r = 1; b %= m; while (e) { if (e & 1) r = r * b % m; b = b * b % m; e >>= 1; } return r; }
static void ntt(uint64_t *a, int inv, uint64_t m, uint64_t g) {
    for (uint32_t i = 1, j = 0; i < NN; i++) { uint32_t bit = NN >> 1; for (; j & bit; bit >>= 1) j ^= bit; j ^= bit; if (i < j) { uint64_t t = a[i]; a[i] = a[j]; a[j] = t; } }
    for (uint32_t len = 2; len <= NN; len <<= 1) {
        uint64_t w = pw(g, (m - 1) / len, m); if (inv) w = pw(w, m - 2, m);
        for (uint32_t i = 0; i < NN; i += len) { uint64_t wn = 1; for (uint32_t j = 0; j < len / 2; j++) {
            uint64_t u = a[i + j], v = a[i + j + len / 2] * wn % m; a[i + j] = u + v < m ? u + v : u + v - m; a[i + j + len / 2] = u >= v ? u - v : u + m - v; wn = wn * w % m; } }
    }
    if (inv) { uint64_t ni = pw(NN, m - 2, m); for (uint32_t i = 0; i < NN; i++) a[i] = a[i] * ni % m; }
}
static void square_trunc(uint64_t *a, uint64_t m, uint64_t g) {   /* a <- a^2 truncated to L terms (a has L terms, zero-padded) */
    for (uint32_t i = L; i < NN; i++) a[i] = 0;
    ntt(a, 0, m, g); for (uint32_t i = 0; i < NN; i++) a[i] = a[i] * a[i] % m; ntt(a, 1, m, g);
}
int main(void) {
    uint64_t *a = malloc(sizeof(uint64_t) * NN); uint32_t *res[5];
    for (int q = 0; q < 5; q++) {
        uint64_t m = PR[q];
        for (uint32_t i = 0; i < NN; i++) a[i] = 0;
        for (uint64_t k = 0;; k++) { uint64_t idx = k * (k + 1) / 2; if (idx >= L) break; uint64_t c = (2 * k + 1) % m; a[idx] = (k & 1) ? (m - c) % m : c; }
        square_trunc(a, m, G[q]); square_trunc(a, m, G[q]); square_trunc(a, m, G[q]);
        res[q] = malloc(sizeof(uint32_t) * L); for (uint32_t i = 0; i < L; i++) res[q][i] = (uint32_t)a[i];
    }
    FILE *fo = fopen("a311.bin", "wb"); double *out = malloc(sizeof(double) * L);
    long double t2 = 0, t3 = 0, t6 = 0, t4 = 0, t5 = 0, t11 = 0, t12 = 0;
    for (uint32_t i = 0; i < L; i++) {   /* Garner */
        uint64_t x[5]; for (int q = 0; q < 5; q++) { uint64_t v = res[q][i], m = PR[q];
            for (int r = 0; r < q; r++) { uint64_t inv = pw(PR[r] % m, m - 2, m); v = (v + m - x[r] % m) % m * inv % m; } x[q] = v; }
        long double val = 0, mul = 1;
        if (x[4] > PR[4] / 2) {   /* negative: M - v = 1 + sum (p_q - 1 - x_q) prod_{r<q} p_r, exact for small |tau| */
            val = 1; for (int q = 0; q < 5; q++) { val += (long double)(PR[q] - 1 - x[q]) * mul; mul *= PR[q]; } val = -val;
        } else { for (int q = 0; q < 5; q++) { val += x[q] * mul; mul *= PR[q]; } }
        uint32_t n = i + 1; out[i] = (double)(val / powl((long double)n, 5.5L));
        if (n == 2) t2 = val; if (n == 3) t3 = val; if (n == 4) t4 = val; if (n == 5) t5 = val; if (n == 6) t6 = val; if (n == 11) t11 = val; if (n == 12) t12 = val;
    }
    fwrite(out, sizeof(double), L, fo); fclose(fo);
    printf("tau(2)=%.0Lf tau(3)=%.0Lf tau(4)=%.0Lf tau(5)=%.0Lf tau(6)=%.0Lf tau(11)=%.0Lf tau(12)=%.0Lf\n", t2, t3, t4, t5, t6, t11, t12);
    return 0;
}
