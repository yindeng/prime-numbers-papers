"""exp256 driver: provenance line, then lib consres tables on (1e12, x].  usage: python3 run256.py out.txt nthreads"""
import os, sys, subprocess
LIB = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib')
sys.path.insert(0, LIB)
from primelab import provenance_line
subprocess.run(['make', '-C', LIB, 'primelab/consres', '-s'], check=True)
out, T = sys.argv[1], sys.argv[2]
with open(out, 'w') as f:
    f.write(provenance_line() + '\n'); f.flush()
    subprocess.run([os.path.join(LIB, 'primelab', 'consres'), '-f', '1e12', T, '2e12', '5e12', '1e13'], stdout=f, check=True)
