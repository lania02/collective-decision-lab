# -*- coding: utf-8 -*-
"""Probe: verify E_poly vs float evaluator, then Bernstein B&B bound."""
import sys, os
from fractions import Fraction as F
import numpy as np
_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE); sys.path.insert(0, os.path.dirname(_HERE))
import seq_poly as sp
import seq_ub as ub
import float_eval as fe

m, n = 1/26, 3/5
polys = [sp.E_poly(a, F(m), F(n)) for a in range(4)]
Ts = [ub.to_tensor(p) for p in polys]
rng = np.random.default_rng(3)
S = rng.random((2000,3))
ok = (0.8+0.2*np.minimum(np.minimum(S[:,0]-S[:,1]-S[:,2], S[:,1]-S[:,0]-S[:,2]), S[:,2]-S[:,0]-S[:,1])) >= 0.6-1e-12
S = S[ok]
maxdiff = 0
for r in S[:500]:
    pv = max(float(sp.peval(polys[a], [F(x) for x in r])) for a in range(4))
    fv = fe.E_policy(r.reshape(1,3), m, n)[0]
    maxdiff = max(maxdiff, abs(pv-fv))
print("max poly-vs-float diff", maxdiff)

for tgt in [0.08273, 0.082625]:
    okc, cnt, depth, ubv = ub.certify(Ts, F(tgt), max_boxes=400000)
    print(f"target={tgt} ok={okc} boxes={cnt} depth={depth} ub={float(ubv) if ubv is not None else None}")
