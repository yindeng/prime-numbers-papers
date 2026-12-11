"""Grade exp 721 against pred721.txt. usage: python3 grade721.py out721.txt"""
import sys
L = [79, 83, 89, 97, 101, 103, 107, 109, 113]
rows = {}; cur = None
for line in open(sys.argv[1]):
    t = line.split()
    if t and t[0] == 'l':
        cur = int(t[1]); rows[cur] = {'rank': int(t[3]), 'D': int(t[5]), 'qs': []}
    elif t and t[0] == 'q' and cur is not None:
        if 'undetermined' in t: rows[cur]['qs'].append((int(t[1]), None)); continue
        rows[cur]['qs'].append((int(t[1]), {'consistent': t[5] == 'True', 'trace': t[10] == 'OK', 'cp': t[12]}))
missing = [l for l in L if l not in rows]
p1 = [(l, rows[l]['rank'], rows[l]['D']) for l in L if l in rows]
p1ok = not missing and all(r == d for _, r, d in p1)
tested = [(l, q, x) for l in L if l in rows for q, x in rows[l]['qs'] if x is not None]
und = [(l, q) for l in L if l in rows for q, x in rows[l]['qs'] if x is None]
p2ok = bool(tested) and all(x['trace'] and x['consistent'] for _, _, x in tested)
cpt = [(l, q, x['cp']) for l, q, x in tested if x['cp'] != 'n/a']
p3ok = bool(cpt) and all(c == 'EQUAL' for _, _, c in cpt)
print('missing l:', missing)
print('P1 rank = D(l):', 'PASS' if p1ok else 'FAIL', p1)
print(f'P2 traces + consistency: {"PASS" if p2ok else "FAIL"}  tested pairs {len(tested)}, undetermined pairs {len(und)} {und}')
for l, q, x in tested:
    if not (x['trace'] and x['consistent']): print('   failing', l, q, x)
print(f'P3 char polys: {"PASS" if p3ok else "FAIL"}  computable pairs {len(cpt)}, n/a {len(tested) - len(cpt)}')
for l, q, c in cpt:
    if c != 'EQUAL': print('   failing', l, q, c)
