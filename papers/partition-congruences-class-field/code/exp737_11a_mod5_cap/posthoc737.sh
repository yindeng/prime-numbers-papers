#!/bin/bash
# Exp 737 post hoc (not registered): ./posthoc737.sh WORKDIR (WORKDIR/h737 built by run737.sh) > posthoc737.txt
# (1) log-normal model (exp 731) on the 5 | h subset; (2) both models on all fresh twists, as in exp 736;
# (3) 37a control: vanishing by 3 | h and 5 | h on exp 732's 37a twists (no rational torsion, no congruence expected).
W=$(realpath "$1"); cd "$(dirname "$0")"
echo "## (1) log-normal on cond737.txt"; python3 ../exp731_twist_discretisation/disc731.py 37a cond737.txt
echo "## (2a) log-normal on out737.txt"; python3 ../exp731_twist_discretisation/disc731.py 37a out737.txt
echo "## (2b) random-matrix on out737.txt"; python3 ../exp732_rmt_lower_tail/rmt732.py 37a out737.txt
echo "## (3) 37a control, out732_37a.txt (N = 3 mod 4): ell, divisible-by-ell h?, twists, vanishing share"
grep -v '^#' ../exp732_rmt_lower_tail/out732_37a.txt | awk '{print $1}' | "$W/h737" > "$W/h37.txt"
python3 - "$W/h37.txt" <<'PY'
import sys
h = dict(tuple(map(int, l.split())) for l in open(sys.argv[1]))
R = [l.split() for l in open('../exp732_rmt_lower_tail/out732_37a.txt') if l[0] != '#']
for ell in (3, 5):
    for d in (True, False):
        S = [r for r in R if (h[int(r[0])] % ell == 0) == d]
        z = sum(1 for r in S if r[3] == '0'); print(ell, d, len(S), f'{z / len(S):.4f}')
PY
