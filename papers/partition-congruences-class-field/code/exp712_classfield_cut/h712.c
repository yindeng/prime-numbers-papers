/* Exp 712: h(-N) for N = 24n - 1, n <= N1, by counting reduced forms (a,b,c), D = 4ac - b^2 = N (as exp 616's cn616 and
   exp 711's im711, all D = 3 mod 4 below 24 N1), then 0 for N not squarefree. Output: uint32 h[n], n = 0..N1, to OUT.
   usage: h712 N1 OUT */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <omp.h>
typedef long long ll;
int main(int argc, char **argv) {
    ll N1 = atoll(argv[1]), Y = 24 * N1; ll M = (Y - 3) / 4 + 1;
    uint32_t *h = calloc(M, 4);
    #pragma omp parallel
    {   int t = omp_get_thread_num(), T = omp_get_num_threads(); ll lo = M*t/T, hi = M*(t+1)/T;
        for (ll a = 1; 3*a*a < Y; a++) for (ll b = 1; b <= a; b += 2) {
            ll p0 = 4*a*a - b*b; if (p0 >= Y) continue; ll i0 = (p0 - 3) / 4; uint32_t w = b < a ? 2 : 1;
            if (i0 >= lo && i0 < hi) h[i0] += 1;
            ll i = i0 + a; if (i < lo) i += ((lo - i + a - 1) / a) * a;
            for (; i < hi; i += a) h[i] += w; } }
    uint32_t *out = calloc(N1 + 1, 4); char *sf = malloc(N1 + 1);
    for (ll n = 0; n <= N1; n++) sf[n] = 1;
    sf[0] = 0;
    for (ll q = 5; q * q < Y; q += 2) {   /* q odd, q != 3 (N = 24n - 1 is prime to 6); mark q^2 | N */
        ll q2 = q * q; int prime = 1; for (ll d = 3; d * d <= q; d += 2) if (q % d == 0) { prime = 0; break; }
        if (!prime || q == 3) continue;
        /* 24n = 1 mod q2: n = 24^-1 mod q2 */
        ll x = 1, y = 0, a = 24 % q2, m = q2, x1 = 0, y1 = 1; ll aa = a, mm = m;
        while (mm) { ll qq = aa / mm, t = aa - qq*mm; aa = mm; mm = t; t = x - qq*x1; x = x1; x1 = t; t = y - qq*y1; y = y1; y1 = t; }
        ll n0 = ((x % q2) + q2) % q2;
        for (ll n = n0; n <= N1; n += q2) sf[n] = 0; }
    for (ll n = 1; n <= N1; n++) out[n] = sf[n] ? h[(24*n - 1 - 3) / 4] : 0;
    FILE *f = fopen(argv[2], "wb"); fwrite(out, 4, N1 + 1, f); fclose(f);
    return 0;
}
