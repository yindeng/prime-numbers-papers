// exp29: per-block pair counts. For each even h<=H and each block b of odd integers [2*b*BL+1, 2*(b+1)*BL+1),
// count #{p in block, p<=N : p, p+h prime}. Output binary uint32 array cnt[nh][nb], header text on stderr.
// usage: ./pairblocks N H BLOCKLOG out.bin
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
int main(int argc, char **argv) {
    uint64_t N = strtoull(argv[1], 0, 10), H = strtoull(argv[2], 0, 10);
    int BLOG = atoi(argv[3]); const char *out = argv[4];
    uint64_t BL = 1ULL << BLOG;           // odd-indices per block (BL words*64 ... no: BL bits)
    uint64_t M = N + H + 2, nodd = M/2 + 1, nw = (nodd + 63)/64 + 2;
    uint64_t *B = malloc(nw*8); memset(B, 0xff, nw*8); B[0] &= ~1ULL;
    uint64_t r = (uint64_t)sqrt((double)M) + 1;
    for (uint64_t i = 1; 2*i+1 <= r; i++) if (B[i>>6]>>(i&63)&1) {
        uint64_t p = 2*i+1; for (uint64_t j = (p*p)/2; j < nodd; j += p) B[j>>6] &= ~(1ULL<<(j&63)); }
    for (uint64_t i = nodd; i < nw*64; i++) B[i>>6] &= ~(1ULL<<(i&63));
    uint64_t imaxA = (N-1)/2, nwA = imaxA/64 + 1;
    uint64_t lastmask = (imaxA%64==63) ? ~0ULL : ((1ULL<<(imaxA%64+1))-1);
    uint64_t nh = H/2, wpb = BL/64, nb = (nwA + wpb - 1)/wpb;
    uint32_t *cnt = calloc(nh*nb, 4);
    double *w0sum = calloc(nh, 8);
    #pragma omp parallel for schedule(dynamic, 8)
    for (uint64_t k = 1; k <= nh; k++) {
        uint64_t ws = k>>6, bs = k&63;
        for (uint64_t b = 0; b < nb; b++) {
            uint64_t c = 0, w0 = b*wpb, w1 = w0 + wpb; if (w1 > nwA) w1 = nwA;
            for (uint64_t w = w0; w < w1; w++) {
                uint64_t a = B[w]; if (w == nwA-1) a &= lastmask;
                uint64_t bb = bs ? (B[w+ws]>>bs) | (B[w+ws+1]<<(64-bs)) : B[w+ws];
                c += __builtin_popcountll(a & bb);
            }
            cnt[(k-1)*nb + b] = (uint32_t)c;
            if (b == 0) {  // exact Lambda weights for block 0
                double wsum = 0;
                for (uint64_t w = w0; w < w1; w++) {
                    uint64_t a = B[w]; if (w == nwA-1) a &= lastmask;
                    uint64_t bb = bs ? (B[w+ws]>>bs) | (B[w+ws+1]<<(64-bs)) : B[w+ws];
                    uint64_t x = a & bb;
                    while (x) { int t = __builtin_ctzll(x); x &= x-1;
                        double p = (double)(2*((w<<6)+t)+1); wsum += log(p)*log(p+2.0*k); }
                }
                w0sum[k-1] = wsum;
            }
        }
    }
    FILE *f = fopen(out, "wb"); fwrite(cnt, 4, nh*nb, f); fwrite(w0sum, 8, nh, f); fclose(f);
    fprintf(stderr, "N=%llu H=%llu BLOG=%d nh=%llu nb=%llu blocksize_ints=%llu\n",
        (unsigned long long)N, (unsigned long long)H, BLOG, (unsigned long long)nh, (unsigned long long)nb, (unsigned long long)(2*BL));
    return 0;
}
