"""Exp 229: registered predicted values from predA.json / predB.json (run229.py).  usage: python3 values229.py
Set A: per cell and k: m_k, c_k = S_k/m_k^2, V_pure = 1 - m_k(1 + c_k); with the measured density the rule is
V = 1 - mhat (1 + c_k) (applied in ana229.py).  Set B: V_k Simpson-averaged over L with weights w * m_k."""
import json, math


def load(fn):
    return json.load(open(fn))


def setA():
    r = load('predA.json'); out = {}
    for c in r['cells'].values():
        out[c['name']] = {'Y': c['Y'], 'L': c['L'], 'm': c['m'], 'c': [s / m ** 2 for s, m in zip(c['S'], c['m'])],
                          'V': [1 - m * (1 + s / m ** 2) for s, m in zip(c['S'], c['m'])]}
    return out


def setB():
    r = load('predB.json'); acc = {}
    for c in r['cells'].values():
        a = acc.setdefault(c['name'], {'Y': c['Y'], 'num': [0] * 4, 'den': [0] * 4, 'n': 0})
        for k in range(4):
            m = c['m'][k]; V = 1 - m * (1 + c['S'][k] / m ** 2)
            a['num'][k] += c['w'] * m * V; a['den'][k] += c['w'] * m
        a['n'] += 1
    return {n: {'Y': a['Y'], 'V': [x / y for x, y in zip(a['num'], a['den'])], 'npts': a['n']} for n, a in acc.items()}


if __name__ == '__main__':
    print(load('predA.json')['provenance'])
    print('SET A  (V_pure uses the extracted density; the registered V uses the measured one: V = 1 - mhat (1 + c))')
    print(f'{"cell":18s} {"Y":>8s}  ' + '  '.join(f'm{k}       c{k}       Vpure{k}' for k in range(1, 5)))
    for n, a in setA().items():
        print(f'{n:18s} {a["Y"]:8d}  ' + '  '.join(f'{a["m"][k]:.6f} {a["c"][k]:8.5f} {a["V"][k]:.5f}' for k in range(4)))
    try:
        b = setB()
        print('\nSET B  (X = 2^34, [X, 2X), H = 2^i; Simpson over L)')
        print(f'{"cell":8s} {"theta":>6s} ' + ' '.join(f'{"V" + str(k):>8s}' for k in range(1, 5)) + '   V2-V3    V3-V4')
        for n, a in b.items():
            i = int(n.split('i')[1]); V = a['V']
            print(f'{n:8s} {i / 34:6.3f} ' + ' '.join(f'{v:8.5f}' for v in V) + f'  {V[1] - V[2]:+.5f} {V[2] - V[3]:+.5f}'
                  + ('' if a['npts'] == 3 else f'  (npts={a["npts"]})'))
    except FileNotFoundError:
        pass
