"""Timing / feasibility of exact Fraction B&B for locked policy."""
import time, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import certify_static as cs

alpha = F(53,100); beta = F(1,2)
MAJ,J1,J2,J3 = cs.MAJ,cs.J1,cs.J2,cs.J3
# rules
rules = {
 (0,1): [{0:alpha, J3:1-alpha}, {J2:1}, {J1:1}, {J1:beta, J2:1-beta}],
 (0,2): [{0:alpha, J2:1-alpha}, {J3:1}, {J1:1}, {J1:beta, J3:1-beta}],
 (1,2): [{0:alpha, J1:1-alpha}, {J3:1}, {J2:1}, {J2:beta, J3:1-beta}],
}
mu = {(0,1):F(1,3),(0,2):F(1,3),(1,2):F(1,3)}

for U in [F(39,400), F(98,1000), F(1,10)]:
    for mw in [F(1,200), F(1,120)]:
        t0=time.time()
        worst=F(0); stack=[([F(0)]*3,[F(1)]*3)]; n=0; un=0
        while stack:
            L,Ub=stack.pop(); n+=1
            if not cs.box_feasible(L,Ub): continue
            b=cs.expected_ub(L,Ub,mu,rules)
            if b>worst: worst=b
            if b<=U: continue
            w=max(Ub[k]-L[k] for k in range(3))
            if w<=mw: un+=1; continue
            ax=max(range(3),key=lambda k:Ub[k]-L[k]); mid=(L[ax]+Ub[ax])/2
            L1,U1=list(L),list(Ub); L2,U2=list(L),list(Ub); U1[ax]=mid; L2[ax]=mid
            stack.append((L1,U1)); stack.append((L2,U2))
        print(f"U={float(U):.4f} mw={float(mw):.4f} boxes={n} unresolved={un} worst={float(worst):.6f} t={time.time()-t0:.1f}s")
