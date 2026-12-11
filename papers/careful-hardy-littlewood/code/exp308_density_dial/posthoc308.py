"""Exp 308 post hoc (review): the mod-4 half is f(2^k m) = chi_{-4}(m) (f(2) = +1, not chi(2) = 0), so
S(x) = #{k >= 0 : floor(x/2^k) mod 4 in {1, 2}}  (logarithmic, at most log2 x + 1; not bounded).  Checks every checkpoint.
Usage: python3 posthoc308.py > posthoc308_out.txt"""
def S(x):
    c, k = 0, 0
    while x >> k: c += ((x >> k) % 4) in (1, 2); k += 1
    return c
bad = 0; n = 0
for path in ('half308_1e11.txt', 'half308_1e10_self.txt'):
    for l in open(path):
        if l.startswith('C '):
            t = l.split(); x = int(t[1]); n += 1; bad += int(t[3]) != S(x)
print(f"mod4_3 column vs exact formula: {n} checkpoints, {bad} mismatches")
x = (4 ** 13 - 1) // 3; print(f"example: S((4^13 - 1)/3 = {x}) = {S(x)} (= 2*13 - 1); S(x) <= number of binary digits of x = {(10**11).bit_length()} for x <= 1e11")
