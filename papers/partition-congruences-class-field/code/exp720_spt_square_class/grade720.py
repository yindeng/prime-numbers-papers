"""Exp 720 grader: P1 and P2 of pred720.txt from out720.txt. A predicted polynomial printed as None (a factor past the
1000-trace bound) counts as n/a, as pred720.txt says; the first version of this grader missed that spelling (see the note)."""
import re, sys
P1L = [79, 83, 89, 97, 101, 103, 107, 109, 113]; P2L = [53, 59, 61, 67, 71, 73] + P1L
rank, cp = {}, {}
for line in open(sys.argv[1]):
    m = re.match(r'l=(\d+) rank (\d+) of \d+ on n<=\d+ g (\S+) predicted_rank (\S+)', line)
    if m: rank[int(m[1])] = (int(m[2]), m[4]); continue
    m = re.match(r'l=(\d+) Q=(\d+) rows (\d+) failures (\d+) measured (\[.*?\]) predicted (.*)$', line.strip())
    if m: cp[(int(m[1]), int(m[2]))] = (int(m[4]), m[5], m[6]); continue
    m = re.match(r'l=(\d+) Q=(\d+) too few rows', line)
    if m: cp[(int(m[1]), int(m[2]))] = (None, None, 'too few rows')
print("P1: rank = 1 + g on fresh l")
ok1 = True
for l in P1L:
    r, pr = rank.get(l, (None, 'missing')); good = pr != 'n/a' and pr != 'missing' and r == int(pr)
    ok1 &= good; print(f"  l={l} rank {r} predicted {pr} {'ok' if good else 'FAIL'}")
print("P1", "PASS" if ok1 else "FAIL", f"({sum(1 for l in P1L if rank.get(l, (0, 'x'))[1] not in ('n/a', 'missing', 'x') and rank[l][0] == int(rank[l][1]))}/{len(P1L)})")
print("P2: T5, T7 charpolys and 0 failing rows, l = 53..113")
graded = agree = 0; bad = []
for l in P2L:
    for q in (5, 7):
        if (l, q) not in cp: bad.append((l, q, 'missing')); continue
        f, meas, pred = cp[(l, q)]
        if f is None: bad.append((l, q, 'too few rows')); continue
        if f != 0: bad.append((l, q, f, 'failing rows')); print(f"  l={l} Q={q} failures {f} FAIL"); continue
        if pred in ('n/a', 'None'): print(f"  l={l} Q={q} failures 0, polynomial n/a"); continue
        graded += 1; good = f == 0 and meas == pred
        agree += good
        if not good: bad.append((l, q, f, meas, pred))
        print(f"  l={l} Q={q} failures {f} {'ok' if good else 'FAIL'}")
ok2 = not bad and graded >= 16
print("P2", "PASS" if ok2 else "FAIL", f"({agree}/{graded} gradable agree; {len(bad)} failing or missing)", bad if bad else "")
