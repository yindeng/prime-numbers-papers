"""Exp 716: grade P1, P2 of pred716.txt. usage: grade716.py MODULE_OUT LMFDB_OUT"""
import re, sys
FRESH = [79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139]
M, R, L, D = {}, {}, {}, {}
for line in open(sys.argv[1]):
    m = re.match(r"l=(\d+) Q=(\d+) rows \d+ failures (\d+) charpoly (\[.*\])", line)
    if m: M[(int(m[1]), int(m[2]))] = (eval(m[4]), int(m[3]))
    m = re.match(r"l=(\d+) rank (\d+) of (\d+)", line)
    if m: R[int(m[1])] = (int(m[2]), int(m[3]))
for line in open(sys.argv[2]):
    m = re.match(r"l=(\d+) Q=(\d+) lmfdb_charpoly (.*)", line)
    if m: L[(int(m[1]), int(m[2]))] = None if m[3] == 'n/a' else eval(m[3])
    m = re.match(r"l=(\d+) d=(\d+)", line)
    if m: D[int(m[1])] = int(m[2])
p1 = p2 = True; n1 = n2 = 0
for l in FRESH:
    if l not in D or l not in R: print(f"l={l} ungraded (lmfdb {'yes' if l in D else 'no'}, module {'yes' if l in R else 'no'})"); continue
    d = D[l]; r, nv = R[l]
    ok1 = (r == d) if d <= 6 else (r == nv); n1 += 1; p1 &= ok1
    det = []
    if d <= 6 and r == d:
        for q in (5, 7, 11, 13):
            if q == l or L.get((l, q)) is None: continue
            mp, fail = M[(l, q)]; ok = (mp == L[(l, q)] and fail == 0); n2 += 1; p2 &= ok
            det.append(f"Q{q} {'ok' if ok else 'DIFF ' + str(mp) + ' vs ' + str(L[(l, q)]) + ' fail ' + str(fail)}")
    print(f"l={l} d={d} r={r} P1 {'ok' if ok1 else 'FAIL'} " + ' '.join(det))
print(f"P1 {'PASS' if p1 and n1 else 'FAIL'} ({n1} primes graded)")
print(f"P2 {'PASS' if p2 and n2 else 'FAIL'} ({n2} polynomials graded)")
