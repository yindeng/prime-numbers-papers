"""Exp 208: check that run208.py's resume reproduces an uninterrupted run exactly (small band, killed after a checkpoint).
-> resume208_check_out.txt"""
import os, subprocess, sys, time, signal
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
args = ['20000', '26000', '13', '0', '1', '0.05', '7', '1', '4']
for t in ('rcA', 'rcB'):
    for f in (f'run208_{t}.npz',):
        if os.path.exists(os.path.join(HERE, f)): os.remove(os.path.join(HERE, f))
subprocess.run([sys.executable, 'run208.py', 'rcA'] + args, cwd=HERE, capture_output=True, check=True)
p = subprocess.Popen([sys.executable, 'run208.py', 'rcB'] + args, cwd=HERE, stdout=subprocess.PIPE, text=True, start_new_session=True)
for line in p.stdout:
    if line.startswith('50/'): os.killpg(p.pid, signal.SIGKILL); break
p.wait()
mid = int(np.load(os.path.join(HERE, 'run208_rcB.npz'))['done'])
r = subprocess.run([sys.executable, 'run208.py', 'rcB'] + args, cwd=HERE, capture_output=True, text=True, check=True)
a, b = np.load(os.path.join(HERE, 'run208_rcA.npz')), np.load(os.path.join(HERE, 'run208_rcB.npz'))
same = all(np.array_equal(a[k], b[k]) for k in ('acc', 'accs', 'diagb'))
msg = (f'killed after checkpoint {mid}/{int(a["nchunks"])}, resumed ({"resuming" in r.stdout}); '
       f'acc, accs, diagb bit-identical to the uninterrupted run: {same}; max |diff| {np.abs(a["acc"] - b["acc"]).max():.1e}')
open(os.path.join(HERE, 'resume208_check_out.txt'), 'w').write(msg + '\n'); print(msg)
for t in ('rcA', 'rcB'): os.remove(os.path.join(HERE, f'run208_{t}.npz'))
