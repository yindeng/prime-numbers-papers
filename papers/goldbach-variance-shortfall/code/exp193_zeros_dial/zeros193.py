"""First NZ zeta-zero ordinates (mpmath) -> zeros193.npy (committed: small). Usage: python3 zeros193.py NZ"""
import sys, os, numpy as np, mpmath as mp
from multiprocessing import Pool
mp.mp.dps = 20
def g(n): return float(mp.zetazero(n).imag)
if __name__ == '__main__':
    NZ = int(sys.argv[1])
    with Pool(4) as p: z = p.map(g, range(1, NZ + 1), chunksize=25)
    np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'zeros193.npy'), np.array(z)); print(len(z), z[0], z[-1])
