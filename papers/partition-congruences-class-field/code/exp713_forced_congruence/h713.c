/* Exp 713: h(-N) for N = 24n - 1, n0 < n <= n1, by counting reduced forms (a,b,c), D = 4ac - b^2 (as exp 712's h712.c,
   restricted to the target range: for each (a, odd b <= a) only the progression terms D in [24 n0 - 1, 24 n1 - 1] are
   visited), then 0 for N not squarefree. Output: uint32 h for n = n0+1 .. n1 to OUT.  usage: h713 n0 n1 OUT */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <omp.h>
typedef long long ll;
int main(int argc, char **argv) {
    ll n0 = atoll(argv[1]), n1 = atoll(argv[2]); ll Y = 24 * n1, Ylo = 24 * n0;
    ll M = (Y - 3) / 4 + 1, ILO = (Ylo - 3) / 4;           /* index i of D = 4i + 3 */
    ll W = M - ILO; uint32_t *h = calloc(W, 4);
    #pragma omp parallel
    {   int t = omp_get_thread_num(), T = omp_get_num_threads(); ll lo = ILO + W*t/T, hi = ILO + W*(t+1)/T;
        for (ll a = 1; 3*a*a < Y; a++) for (ll b = 1; b <= a; b += 2) {
            ll p0 = 4*a*a - b*b; if (p0 >= Y) continue; ll i0 = (p0 - 3) / 4; uint32_t w = b < a ? 2 : 1;
            if (i0 >= lo && i0 < hi) h[i0 - ILO] += 1;
            ll i = i0 + a; if (i < lo) i += ((lo - i + a - 1) / a) * a;
            for (; i < hi; i += a) h[i - ILO] += w; } }
    ll K = n1 - n0; char *sf = malloc(K + 1);
    for (ll k = 0; k <= K; k++) sf[k] = 1;
    for (ll q = 5; q * q < Y; q += 2) {
        int prime = 1; for (ll d = 3; d * d <= q; d += 2) if (q % d == 0) { prime = 0; break; }
        if (!prime) continue;
        ll q2 = q * q, aa = 24 % q2, mm = q2, x = 1, x1 = 0;
        while (mm) { ll qq = aa / mm, t = aa - qq*mm; aa = mm; mm = t; t = x - qq*x1; x = x1; x1 = t; }
        ll r = ((x % q2) + q2) % q2;                        /* n = r mod q2 has q^2 | 24n - 1 */
        ll n = n0 + 1 + (((r - (n0 + 1)) % q2) + q2) % q2;
        for (; n <= n1; n += q2) sf[n - n0] = 0; }
    uint32_t *out = calloc(K, 4);
    for (ll n = n0 + 1; n <= n1; n++) out[n - n0 - 1] = sf[n - n0] ? h[(24*n - 1 - 3) / 4 - ILO] : 0;
    FILE *f = fopen(argv[3], "wb"); fwrite(out, 4, K, f); fclose(f); return 0;
}
