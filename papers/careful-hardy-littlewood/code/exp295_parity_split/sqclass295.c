/* Exp 295: the square-class part of sum_p lambda(p+1).  For squarefree s <= SMAX, counts primes p <= x with
   p + 1 = s m^2 (m >= 1), at the same checkpoints as count295 (from 1e4, PER per decade), and prints
   T(x) = sum_s lambda(s) #{p <= x : p + 1 = s m^2} and the s = 2 part alone.  Never uses the lambda sums of count295.
   Deterministic Miller-Rabin (bases 2,3,5,7,11,13,17,19,23,29,31,37: exact below 3.3e24).
   Usage: ./sqclass295 X PER SMAX > out */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef unsigned __int128 u128;
static uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m) { return (u128)a * b % m; }
static uint64_t pw(uint64_t a, uint64_t e, uint64_t m) { uint64_t r = 1; a %= m; while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; } return r; }
static int isprime(uint64_t n) {
    if (n < 2) return 0; static const uint64_t B[] = {2,3,5,7,11,13,17,19,23,29,31,37};
    for (int i = 0; i < 12; i++) { if (n == B[i]) return 1; if (n % B[i] == 0) return 0; }
    uint64_t d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) { uint64_t x = pw(B[i], d, n); if (x == 1 || x == n - 1) continue; int ok = 0;
        for (int r = 1; r < s; r++) { x = mulmod(x, x, n); if (x == n - 1) { ok = 1; break; } } if (!ok) return 0; }
    return 1;
}
static int sqfree_lambda(int s, int *lam) { int k = 0, t = s; for (int p = 2; p * p <= t; p++) { if (t % p == 0) { t /= p; if (t % p == 0) return 0; k++; } } if (t > 1) k++; *lam = (k & 1) ? -1 : 1; return 1; }
static int cmp(const void *a, const void *b) { uint64_t x = *(uint64_t *)a, y = *(uint64_t *)b; return x < y ? -1 : x > y; }
int main(int argc, char **argv) {
    uint64_t X = strtoull(argv[1], 0, 10); int PER = atoi(argv[2]), SMAX = atoi(argv[3]);
    size_t cap = 1 << 20, n = 0; uint64_t *V = malloc(cap * 8);  /* packed: p << 2 | (lambda(s) == -1) << 1 | (s == 2) */
    for (int s = 1; s <= SMAX; s++) { int lam; if (!sqfree_lambda(s, &lam)) continue;
        for (uint64_t m = 1; (uint64_t)s * m * m - 1 <= X; m++) { uint64_t p = (uint64_t)s * m * m - 1;
            if (isprime(p)) { if (n == cap) { cap *= 2; V = realloc(V, cap * 8); } V[n++] = (p << 2) | ((lam < 0) << 1) | (s == 2); } } }
    qsort(V, n, 8, cmp);
    printf("# sqclass295 X=%llu PER=%d SMAX=%d primes=%zu\n", (unsigned long long)X, PER, SMAX, n);
    int64_t T = 0, T2 = 0; size_t j = 0; int gi = 0; double next = 1e4;
    while (next <= (double)X) {
        uint64_t cut = (uint64_t)ceil(next);
        while (j < n && (V[j] >> 2) <= cut) { int neg = (V[j] >> 1) & 1; T += neg ? -1 : 1; if (V[j] & 1) T2 += neg ? -1 : 1; j++; }
        printf("T %llu %lld %lld\n", (unsigned long long)cut, (long long)T, (long long)T2); gi++; next = 1e4 * pow(10.0, (double)gi / PER);
    }
    return 0;
}
