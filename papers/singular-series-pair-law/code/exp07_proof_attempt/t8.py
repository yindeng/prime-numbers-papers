from cusp import *
for D in [(0,2),(0,4),(0,6),(0,10),(0,30),(0,2,6),(0,4,6),(0,6,12),(0,2,6,8),(0,)]:
    S,ap=polys(D); print(D,"done",flush=True)
