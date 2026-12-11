"""exp255 driver: provenance line, then mirror255 tables.  usage: python3 run255.py out.txt nthreads x1 x2 ..."""
import os, sys, subprocess
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
here = os.path.dirname(os.path.abspath(__file__))
out, T, xs = sys.argv[1], sys.argv[2], sys.argv[3:]
subprocess.run(['gcc', '-O3', '-march=native', '-o', os.path.join(here, 'mirror255'),
                os.path.join(here, 'mirror255.c'), '-lpthread', '-lm'], check=True)
with open(out, 'w') as f:
    f.write(provenance_line() + '\n'); f.flush()
    subprocess.run([os.path.join(here, 'mirror255'), T, *xs], stdout=f, check=True)
