import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # experiment root of this file
import sys, numpy as np
sys.path.insert(0, _os.path.join(_ROOT, "close"))
import scan_kappa as sk, cutplane_static as cs
k=1.52
GRID = sk.chamber_grid_k(70,k)
print("GRID size", len(GRID), "max r1", GRID[:,0].max())
t,s,x = sk.solve_static(k)
print("t",t,"s",s, "x", x)
# try always-MAJ explicitly
xm = np.array([0,0,0,1, 0,0,1, 0,0,1.0])
print("E_MAJ at (k-1,0,0):", cs.E_vec(np.array([[k-1,0,0]]), xm), "sup grid", cs.E_vec(GRID,xm).max())
print("argmax", GRID[np.argmax(cs.E_vec(GRID,xm))])
