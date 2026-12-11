/* Origin: moved unchanged from exp207_parallelogram_count/para207.c (exp 208); only this line is new. */
/* Exp 207: prime parallelograms x, x+g, x+o, x+g+o summed over a band of N = 2x+g+o, by shape.
 *
 * Goldbach reading (mode 0): near (fixed) pair p = x, q = x+g (direct link d = g), far pair N-q = x+o, N-p = x+g+o
 * (crossed link e = o), d < e.  Swapped reading (mode 1): near pair {p, N-q} = {x, x+g} with g = e, far {q, N-p}
 * = {x+o, x+o+g} with o = d < g.  Same set of quadruples, same constraints (N band, p/N band, d bin, d < e).
 *
 * For one outer gap g, cell (band b of 1000 p/N, d-bin c) accumulates over near slots x (odd prime powers with
 * lam[x+g] > 0, weight a = lam[x] lam[x+g]) and the admissible inner offsets o (even):
 *   0 Q     a * sum_o del(x+o) del(x+o+g),       del = lam - muz (z-rough local mean), the centred far product
 *   1 M173  a * n_o * m173(g),                   m173 = E[del del] over the far position (HL pair, exp 173 type)
 *   2 M4N   a * sum_o m4(g,o) / S2(g),           HL 4-point centred far product given the near pair (k-resolved)
 *   3 RAW   a * sum_o lam(x+o) lam(x+o+g)        uncentred parallelogram count
 *   4 S4N   a * sum_o S4(g,o) / S2(g)            uncentred HL 4-point given the near pair
 *   5 NEAR  a * n_o
 *   6 S2N   a * n_o * S2(g)                      exp 173's uncentred model (actual near x HL far pair)
 * and, if full, over ALL odd x (weight 1; fully random near pair):
 *   7 CNT n_o, 8 S2CNT n_o S2, 9 S4R sum S4, 10 S2SQ n_o S2^2, 11 M4R sum m4, 12 M173R n_o S2 m173.
 * Local densities per odd slot (2-adic weight 2 per slot): S2(g) = 4 prod_{l>=3} s_l(nu2, 2),
 * S4 = 16 prod_l s_l(nu4, 4), s_l(nu, n) = (1 - nu/l) / (1 - 1/l)^n; for l > z the centred combination is
 * m4 = 16 prod_{l<=z} s4 * [prod_{l>z} s4 - prod_{l>z} s3(0,g,o) - prod_{l>z} s3(0,g,g+o) + prod_{l>z} s2(0,g)].
 * Generic (no coincidence) products are passed in (G4L, G3L, G2L over l > z to infinity; G4S over 5 <= l <= z).
 */
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define NSTAT 13

static inline double s(double l, int nu, int n) {
    double f = 1.0 - 1.0 / l, d = 1.0;
    for (int i = 0; i < n; i++) d *= f;
    return (1.0 - nu / l) / d;
}
static inline int64_t fdiv(int64_t a, int64_t b) { int64_t q = a / b; if ((a % b != 0) && ((a < 0) != (b < 0))) q--; return q; }

/* interval of even o in [lo, hi] -> returns 0 if empty; rounds lo up / hi down to even */
static inline int even_iv(int64_t *lo, int64_t *hi) {
    if (*lo & 1) (*lo)++;
    if (*hi & 1) (*hi)--;
    return *lo <= *hi;
}

static int core(int64_t g, int mode, int64_t N1, int64_t N2, const double *lam, const double *muz, int64_t M,
                const int64_t *pp, int64_t npp, const int64_t *lp, int64_t nlp, int z,
                const int64_t *bandA, int nband, const int64_t *dedges, int ndbin, int full, int nblk, double *out,
                double *m4out, int64_t m4len, double *R4, double *R3a, double *R3b, double *Rs,
                double k4, double k3a, double k3b, double k2, double ks, int64_t omin, int64_t omax, int dbin0, int64_t J, int64_t W,
                int owned)
{
    /* small-prime pair factor S2small = prod_{3<=l<=z} s_l(nu2, 2) */
    double S2small = (g % 3 == 0) ? s(3, 1, 2) : s(3, 2, 2);
    for (int64_t i = 0; i < nlp && lp[i] <= z; i++) {
        double l = (double)lp[i];
        S2small *= (g % lp[i] == 0) ? s(l, 1, 2) : s(l, 2, 2);
    }
    double S2 = 4.0 * S2small * k2, m173 = 4.0 * S2small * (k2 - 1.0);
    int g3 = (g % 3 == 0);
    /* prefix sums over j (o = 2j, o >= 2): PM (m4), PS (S4) ; reuse R3a, R3b as storage */
    double cm = 0.0, cs = 0.0;
    for (int64_t j = 0; j < J; j++) {
        int64_t o = 2 * j;
        double t3;
        if (g3) t3 = (o % 3 == 0) ? s(3, 1, 4) : s(3, 2, 4);
        else t3 = (o % 3 == 0) ? s(3, 2, 4) : 0.0;
        double common = 16.0 * t3 * ks * Rs[j];
        double P4 = k4 * R4[j], P3a = k3a * R3a[j], P3b = k3b * R3b[j];
        double m4 = common * (P4 - P3a - P3b + k2), S4 = common * P4;
        if (j == 0) { m4 = 0.0; S4 = 0.0; }
        if (m4out && j < m4len) { m4out[2 * j] = S4; m4out[2 * j + 1] = m4; }
        cm += m4; cs += S4;
        R3a[j] = cm; R3b[j] = cs;
    }
    double *PM = R3a, *PS = R3b;
    /* far-pair prefix sums over y = N - q >= (N1 - g)/2 (stored from y0; static buffers reused between calls) */
    int64_t Y = M - g, y0 = (N1 - g) / 2 - 2;
    if (y0 < 0) y0 = 0;
    static double *BPb = NULL, *APb = NULL; static int64_t cap = 0;
    if (Y - y0 + 1 > cap) { free(BPb); free(APb); cap = Y - y0 + 1; BPb = malloc(sizeof(double) * cap); APb = malloc(sizeof(double) * cap); }
    double cb = 0.0, ca = 0.0;
    for (int64_t y = y0; y <= Y; y++) {
        if (y & 1) {
            double d1 = lam[y] - muz[y], d2 = lam[y + g] - muz[y + g];
            cb += d1 * d2; ca += lam[y] * lam[y + g];
        }
        BPb[y - y0] = cb; APb[y - y0] = ca;
    }
    double *BP = BPb - y0, *AP = APb - y0;      /* BP[y] valid for y >= y0 */
    int64_t xmax = (N2 - g - 2) / 2;
    for (int pass = 0; pass < (full ? 2 : 1); pass++) {
        int64_t nx = pass ? (xmax + 1) / 2 : npp;
        for (int64_t ix = 0; ix < nx; ix++) {
            int64_t x = pass ? 2 * ix + 1 : pp[ix];
            if (x > xmax) { if (pass) break; else break; }
            double a = 1.0;
            if (!pass) { if (lam[x + g] <= 0.0) continue; a = lam[x] * lam[x + g]; }
            int64_t base_lo = N1 - 2 * x - g, base_hi = N2 - 1 - 2 * x - g;   /* inclusive; even_iv rounds down */
            if (base_lo < omin) base_lo = omin;
            if (base_hi > omax) base_hi = omax;
            if (base_lo > base_hi) continue;
            for (int b = 0; b < nband; b++) {
                int64_t A = bandA[b], B = bandA[b + 1];
                int64_t lo = base_lo, hi = base_hi;
                if (A > 0) { int64_t u = fdiv(1000 * x - A * (2 * x + g), A); if (u < hi) hi = u; }
                { int64_t u = fdiv(1000 * x - B * (2 * x + g), B) + 1; if (u > lo) lo = u; }
                if (lo > hi) continue;
                for (int c = 0; c < ndbin; c++) {
                    int64_t l2 = lo, h2 = hi;
                    if (mode == 0) { if (c != dbin0) continue; }
                    else {
                        if (l2 < dedges[c] + 1) l2 = dedges[c] + 1;
                        if (h2 > dedges[c + 1]) h2 = dedges[c + 1];
                    }
                    if (!even_iv(&l2, &h2)) continue;
                    int64_t b0 = (2 * x + g + l2 - N1) / W, b1 = (2 * x + g + h2 - N1) / W;
                    if (b1 >= nblk) b1 = nblk - 1;
                    if (b0 >= nblk) b0 = nblk - 1;   /* fix (exp 208): N in the tail [N1 + nblk W, N2) belongs to the last block */
                    for (int64_t bk = b0; bk <= b1; bk++) {
                        int64_t l3 = l2, h3 = h2;
                        int64_t ol = N1 + bk * W - 2 * x - g, oh = N1 + (bk + 1) * W - 1 - 2 * x - g;   /* inclusive bound: keeps the last even N when W is odd */
                        if (bk == nblk - 1) oh = N2 - 1 - 2 * x - g;
                        if (l3 < ol) l3 = ol;
                        if (h3 > oh) h3 = oh;
                        if (!even_iv(&l3, &h3)) continue;
                        int64_t jl = l3 / 2, jh = h3 / 2;
                        double n = (double)(jh - jl + 1);
                        double sm = PM[jh] - PM[jl - 1], ss = PS[jh] - PS[jl - 1];
                        double *O = out + (((int64_t)bk * nband + b) * ndbin + c) * NSTAT;
                        if (!pass) {
                            O[0] += a * (BP[x + h3] - BP[x + l3 - 1]);
                            O[1] += a * n * m173;
                            O[2] += a * sm / S2;
                            O[3] += a * (AP[x + h3] - AP[x + l3 - 1]);
                            O[4] += a * ss / S2;
                            O[5] += a * n;
                            O[6] += a * n * S2;
                        } else {
                            O[7] += n; O[8] += n * S2; O[9] += ss; O[10] += n * S2 * S2; O[11] += sm; O[12] += n * S2 * m173;
                        }
                    }
                }
            }
        }
    }
    if (owned) { free(R4); free(R3a); free(R3b); free(Rs); }
    return 1;
}

int run_gap_ref(int64_t g, int mode, int64_t N1, int64_t N2,
            const double *lam, const double *muz, int64_t M,
            const int64_t *pp, int64_t npp, const int64_t *lp, int64_t nlp, int z,
            double G4L, double G3L, double G2L, double G4S,
            const int64_t *bandA, int nband, const int64_t *dedges, int ndbin,
            int full, int nblk, double *out, double *m4out, int64_t m4len)
{
    /* out[blk][band][dbin][stat]: block blk holds N in [N1 + blk W, N1 + (blk+1) W), W = (N2 - N1) / nblk (even) */
    memset(out, 0, sizeof(double) * nblk * nband * ndbin * NSTAT);
    int64_t W = (N2 - N1) / nblk;
    int64_t omin, omax;
    if (mode == 0) { omin = g + 2; omax = N2 - g - 4; }
    else { omin = 2; omax = g - 2; }
    if (omax < omin) return 0;
    int dbin0 = -1;
    if (mode == 0) {
        for (int c = 0; c < ndbin; c++) if (g > dedges[c] && g <= dedges[c + 1]) dbin0 = c;
        if (dbin0 < 0) return 0;
    }
    int64_t J = omax / 2 + 1;
    double *R4 = malloc(sizeof(double) * J), *R3a = malloc(sizeof(double) * J), *R3b = malloc(sizeof(double) * J),
           *Rs = malloc(sizeof(double) * J);
    for (int64_t j = 0; j < J; j++) R4[j] = R3a[j] = R3b[j] = Rs[j] = 1.0;
    double k4 = G4L, k3a = G3L, k3b = G3L, k2 = G2L, ks = G4S;
    int64_t lmax = omax + g;
    for (int64_t i = 0; i < nlp; i++) {
        int64_t li = lp[i];
        if (li > lmax) break;
        double l = (double)li;
        int small = li <= z;
        int64_t gm = g % li, inv2 = (li + 1) / 2;
        double g4 = s(l, 4, 4), g3 = s(l, 3, 3), g2 = s(l, 2, 2);
        if (gm == 0) {
            int64_t j0 = 0;
            if (small) {
                ks *= s(l, 2, 4) / g4;
                double f = s(l, 1, 4) / s(l, 2, 4);
                for (int64_t j = j0; j < J; j += li) Rs[j] *= f;
            } else {
                k4 *= s(l, 2, 4) / g4; k3a *= s(l, 2, 3) / g3; k3b *= s(l, 2, 3) / g3; k2 *= s(l, 1, 2) / g2;
                double f4 = s(l, 1, 4) / s(l, 2, 4), f3 = s(l, 1, 3) / s(l, 2, 3);
                for (int64_t j = j0; j < J; j += li) { R4[j] *= f4; R3a[j] *= f3; R3b[j] *= f3; }
            }
        } else {
            int64_t cls[3] = {0, gm, li - gm};
            for (int t = 0; t < 3; t++) {
                int64_t j0 = (cls[t] % li) * inv2 % li;
                if (small) {
                    double f = (t == 0 ? s(l, 2, 4) : s(l, 3, 4)) / g4;
                    for (int64_t j = j0; j < J; j += li) Rs[j] *= f;
                } else if (t == 0) {
                    double f4 = s(l, 2, 4) / g4, f3 = s(l, 2, 3) / g3;
                    for (int64_t j = j0; j < J; j += li) { R4[j] *= f4; R3a[j] *= f3; R3b[j] *= f3; }
                } else {
                    double f4 = s(l, 3, 4) / g4, f3 = s(l, 2, 3) / g3;
                    double *R3 = (t == 1) ? R3a : R3b;
                    for (int64_t j = j0; j < J; j += li) { R4[j] *= f4; R3[j] *= f3; }
                }
            }
        }
    }
    return core(g, mode, N1, N2, lam, muz, M, pp, npp, lp, nlp, z, bandA, nband, dedges, ndbin, full, nblk, out, m4out, m4len,
                R4, R3a, R3b, Rs, k4, k3a, k3b, k2, ks, omin, omax, dbin0, J, W, 1);
}

/* Fast path (same values as run_gap_ref): for l not dividing g, the factor at l depends only on which of o, o - g, o + g
 * l divides, so each product is a product of precomputed tables over even m (index m/2):
 *   A4(m) = prod_{l | m, l > z} s4(2)/g4, B4(m) = prod_{l | m, l > z} s4(3)/g4, A3(m) = prod_{l | m, l > z} s3(2)/g3,
 *   As(m) = prod_{l | m, 5 <= l <= z} s4(2)/g4, Bs(m) = prod_{l | m, 5 <= l <= z} s4(3)/g4;
 *   R4 = A4(o) B4(|o-g|) B4(o+g), R3a = A3(o) A3(|o-g|), R3b = A3(o) A3(o+g), Rs = As(o) Bs(|o-g|) Bs(o+g),
 * then for each prime l >= 5 dividing g the factor at o = 0 mod l is replaced by the l | g one. Tables cover m <= 2 N2. */
int run_gap(int64_t g, int mode, int64_t N1, int64_t N2,
            const double *lam, const double *muz, int64_t M,
            const int64_t *pp, int64_t npp, const int64_t *lp, int64_t nlp, int z,
            double G4L, double G3L, double G2L, double G4S,
            const int64_t *bandA, int nband, const int64_t *dedges, int ndbin,
            int full, int nblk, double *out, double *m4out, int64_t m4len,
            const double *A4, const double *B4, const double *A3, const double *As, const double *Bs, int64_t ntab)
{
    memset(out, 0, sizeof(double) * nblk * nband * ndbin * NSTAT);
    int64_t W = (N2 - N1) / nblk;
    int64_t omin, omax;
    if (mode == 0) { omin = g + 2; omax = N2 - g - 4; }
    else { omin = 2; omax = g - 2; }
    if (omax < omin) return 0;
    int dbin0 = -1;
    if (mode == 0) {
        for (int c = 0; c < ndbin; c++) if (g > dedges[c] && g <= dedges[c + 1]) dbin0 = c;
        if (dbin0 < 0) return 0;
    }
    int64_t J = omax / 2 + 1;
    if ((omax + g) / 2 >= ntab) return -1;
    static double *RB = NULL; static int64_t rcap = 0;          /* reused buffers (core frees only when owned) */
    if (4 * J > rcap) { free(RB); rcap = 4 * J; RB = malloc(sizeof(double) * rcap); }
    double *R4 = RB, *R3a = RB + J, *R3b = RB + 2 * J, *Rs = RB + 3 * J;
    int64_t gh = g / 2;
    for (int64_t j = 0; j < J; j++) {
        int64_t im = j > gh ? j - gh : gh - j, ip = j + gh;
        R4[j] = A4[j] * B4[im] * B4[ip];
        R3a[j] = A3[j] * A3[im];
        R3b[j] = A3[j] * A3[ip];
        Rs[j] = As[j] * Bs[im] * Bs[ip];
    }
    double k4 = G4L, k3a = G3L, k3b = G3L, k2 = G2L, ks = G4S;
    int64_t r = g;
    while (r % 2 == 0) r /= 2;
    while (r % 3 == 0) r /= 3;
    for (int64_t i = 0; i < nlp && r > 1; i++) {
        int64_t li = lp[i];
        if (li * li > r) { li = r; }
        if (r % li) continue;
        while (r % li == 0) r /= li;
        double l = (double)li;
        double g4 = s(l, 4, 4), g3 = s(l, 3, 3), g2 = s(l, 2, 2);
        double a4 = s(l, 2, 4) / g4, b4 = s(l, 3, 4) / g4, a3 = s(l, 2, 3) / g3;
        if (li <= z) {
            ks *= a4;
            double f = (s(l, 1, 4) / s(l, 2, 4)) / (a4 * b4 * b4);
            for (int64_t j = 0; j < J; j += li) Rs[j] *= f;
        } else {
            k4 *= a4; k3a *= a3; k3b *= a3; k2 *= s(l, 1, 2) / g2;
            double f4 = (s(l, 1, 4) / s(l, 2, 4)) / (a4 * b4 * b4), f3 = (s(l, 1, 3) / s(l, 2, 3)) / (a3 * a3);
            for (int64_t j = 0; j < J; j += li) { R4[j] *= f4; R3a[j] *= f3; R3b[j] *= f3; }
        }
    }
    return core(g, mode, N1, N2, lam, muz, M, pp, npp, lp, nlp, z, bandA, nband, dedges, ndbin, full, nblk, out, m4out, m4len,
                R4, R3a, R3b, Rs, k4, k3a, k3b, k2, ks, omin, omax, dbin0, J, W, 0);
}
