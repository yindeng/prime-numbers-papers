"""Exp 126: |V*(theta) - F_z(1-theta)| with F_z from Olshanski's exact one-point law (theta <= 1/2) -> olsh126_out.txt."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from olsh126 import one_minus_F
from hlstar126 import Vstar

print(provenance_line())
print("|V*(theta) - F_z(1-theta)| with F_z from Olshanski's exact one-point density (theta <= 1/2):")
for z in [2, 3, 0.3, 0.5, 0.75, 1.25, 1.5]:
    print(f'z={z}:', ' '.join('%.1e' % abs(float(1 - one_minus_F(z, th) - Vstar(z, th))) for th in [0.1, 0.2, 0.3, 0.4, 0.5]))
