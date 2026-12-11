"""exp263 driver: build tri263, write provenance line, count to 1e12.  usage: python3 run263.py tables263.txt nthreads"""
import os, sys, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
subprocess.run(['gcc', '-O3', '-march=native', '-o', os.path.join(HERE, 'tri263'), os.path.join(HERE, 'tri263.c'), '-lpthread', '-lm'], check=True)
out, T = sys.argv[1], sys.argv[2]
with open(out, 'w') as f:
    f.write(provenance_line() + '\n'); f.flush()
    subprocess.run([os.path.join(HERE, 'tri263'), T, '1e10', '1e11', '1e12'], stdout=f, check=True)
