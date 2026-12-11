# Convergence in J of the end-to-end identity (A) vs (B): |A-B| must decay like 1/J.
import io, contextlib, re
src = open('t6_endtoend.py').read().split("\nrun(1, 30.0")[0]
ns = {}
exec(src, ns)
for J in (10, 40, 160, 640):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        ns['run'](3, 41.5, 3.0, 2.5, 16.0, J)
    out = buf.getvalue()
    d = re.findall(r"\|A-B\| = ([0-9.e+-]+)", out)
    print(f"J={J:4d}: |A-B| for Sigma_+ = {d[0]},  for Sigma_0 = {d[1]}")
