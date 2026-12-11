"""Exp 717: grade P1, P2 of pred717.txt from spt717.py output. usage: grade717.py OUT"""
import re, sys
FRESH = [53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139]
pr, rk, cp, few = {}, {}, {}, set()
for line in open(sys.argv[1]):
    m = re.match(r"l=(\d+) predicted rank (\d+).*?(\(LEVEL-6 DATA MISSING\))?$", line.strip())
    if m: pr[int(m[1])] = (int(m[2]), bool(m[3]))
    m = re.match(r"l=(\d+) rank (\d+) of (\d+)", line)
    if m: rk[int(m[1])] = (int(m[2]), int(m[3]))
    m = re.match(r"l=(\d+) Q=(\d+) rows \d+ failures (\d+) charpoly (\[.*?\]) predicted (.*)$", line.strip())
    if m: cp[(int(m[1]), int(m[2]))] = (eval(m[4]), int(m[3]), None if m[5] == 'None' else eval(m[5]))
    m = re.match(r"l=(\d+) Q=(\d+) too few rows", line)
    if m: few.add((int(m[1]), int(m[2])))   # measurement missing: counted as a P2 failure (review)
p1 = p2 = True; n1 = n2 = 0
for l in FRESH:
    if l not in pr or pr[l][1]: print(f"l={l} ungraded (no level-6 data or not run)"); continue
    want, _ = pr[l]; r, nv = rk[l]; det = []
    if want < nv: ok = r == want; n1 += 1; p1 &= ok; det.append(f"rank {r} vs {want} {'ok' if ok else 'FAIL'}")
    else: det.append(f"rank {r}, predicted {want} >= {nv} vectors: ungraded")
    for q in (5, 7):
        if (l, q) in few: n2 += 1; p2 = False; det.append(f"Q{q} MEASUREMENT MISSING"); continue
        if (l, q) not in cp or cp[(l, q)][2] is None: continue
        meas, fail, pred = cp[(l, q)]; ok = meas == pred and fail == 0; n2 += 1; p2 &= ok
        det.append(f"Q{q} {'ok' if ok else 'FAIL'}")
    print(f"l={l} " + ' '.join(det))
print(f"P1 {'PASS' if p1 and n1 else 'FAIL'} ({n1} graded)"); print(f"P2 {'PASS' if p2 and n2 else 'FAIL'} ({n2} graded)")
