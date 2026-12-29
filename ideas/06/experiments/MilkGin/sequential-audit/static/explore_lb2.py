"""Broader exact Fraction lower-bound search (maximize L)."""
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import certify_static as cs

def L_for(worlds, weights):
    regs=[cs.regret_vec(r) for r in worlds]
    best=None
    for d in cs.designs_all():
        nout=3 if d[0]==d[1] else 4
        Ps=[cs.out_probs(r,d) for r in worlds]
        for rule in itertools.product(range(4),repeat=nout):
            ev=F(0)
            for w in range(len(worlds)):
                e=sum(Ps[w][o]*regs[w][rule[o]] for o in range(nout))
                ev+=weights[w]*e
            if best is None or ev<best: best=ev
    return best

best_overall=None
for pk in range(30,35):          # p = k/80
    p=F(pk,80)
    for qk in range(0,5):         # q = k/80
        q=F(qk,80)
        worlds=[(1,p,p),(p,1,p),(p,p,1),(q,q,q)]
        if not all(cs.feasible_world(w) for w in worlds): continue
        for w4k in range(24,30):  # w4 = k/250
            w4=F(w4k,250); w=(1-w4)/3
            weights=[w,w,w,w4]
            L=L_for(worlds,weights)
            if best_overall is None or L>best_overall[0]:
                best_overall=(L,worlds,weights)
                print(f"NEW p={float(p):.4f} q={float(q):.4f} w4={float(w4):.4f} L={float(L):.6f} {L}")

L,worlds,weights=best_overall
print("\nBEST",L,float(L))
print("worlds",[[str(x) for x in w] for w in worlds])
print("weights",[str(x) for x in weights])
