# -*- coding: utf-8 -*-
"""Exact Fraction lower bound for candidate rational dual worlds/weights."""
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import certify_static as cs

def L_for(worlds, weights):
    regs=[cs.regret_vec(r) for r in worlds]
    best=None; bestinfo=None
    for d in cs.designs_all():
        nout=3 if d[0]==d[1] else 4
        Ps=[cs.out_probs(r,d) for r in worlds]
        for rule in itertools.product(range(4),repeat=nout):
            ev=F(0)
            for w in range(len(worlds)):
                e=sum(Ps[w][o]*regs[w][rule[o]] for o in range(nout))
                ev+=weights[w]*e
            if best is None or ev<best: best=ev; bestinfo=(d,rule)
    return best,bestinfo

def build(p,q0,t):
    worlds=[(1,p,p),(p,1,p),(p,p,1),(q0,q0,q0)]
    w=(1-t)/3
    weights=[w,w,w,t]
    return worlds,weights

# suggested rationals
cands = {
 "den1e6": (F(393483,1000000), F(17057,1000000), F(116136,1000000)),
 "den1e6_p400": (F(2,5), F(17057,1000000), F(116136,1000000)),
 "p3934832_q170569_t1161361": (F(3934832,10000000),F(170569,10000000),F(1161361,10000000)),
}
for name,(p,q0,t) in cands.items():
    worlds,weights=build(p,q0,t)
    assert all(cs.feasible_world(w) for w in worlds), name
    L,info=L_for(worlds,weights)
    print(f"{name}: L={float(L):.8f} {L}  design={info[0]} rule={info[1]}")
