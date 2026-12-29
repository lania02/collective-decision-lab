# -*- coding: utf-8 -*-
"""独立核验：精确有理 E_vec 在 D(κ) 上的稠密网格 + 随机有理点真实最大悔损，
与 B&B 报告的 leaf U/c、ψ/c 对比。仅数值核验，不构成证书。"""
import os, sys, json, random
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP); sys.path.insert(0, HERE)
import exact_static as es

C5 = F(1, 5)
PAIRS = [(0,1,2),(0,2,1),(1,2,0)]
plans = json.load(open(os.path.join(HERE, "..", "..", "round6", "static_window",
                    "witness_cutplane.json"), encoding="utf-8"))
cert = json.load(open(os.path.join(HERE, "static_window.json"), encoding="utf-8"))


def acc(r):
    return [1-C5*(r[0]+r[1]+r[2]),
            1-C5+C5*(r[0]-r[1]-r[2]), 1-C5+C5*(r[1]-r[0]-r[2]),
            1-C5+C5*(r[2]-r[0]-r[1])]


def evec(x, r):
    a,b,c,d,e,f,g,y,p,q = x
    A = acc(r); am = max(range(4), key=lambda t: A[t])
    reg = [A[am]-A[t] for t in range(4)]
    tot = F(0)
    for (i,j,k2) in PAIRS:
        xi, xj = r[i], r[j]
        p10=xi*(1-xj); p01=(1-xi)*xj; p11=xi*xj; p00=(1-xi)*(1-xj)
        w10={1+i:a,1+j:b,1+k2:c,0:d}; w01={1+j:a,1+i:b,1+k2:c,0:d}
        w11={1+i:e/2,1+j:e/2,1+k2:f,0:g}; w00={1+i:y/2,1+j:y/2,1+k2:p,0:q}
        def act(w): return sum((wt*reg[ai] for ai,wt in w.items()), F(0))
        tot += p10*act(w10)+p01*act(w01)+p11*act(w11)+p00*act(w00)
    return tot/3


def feas(r, h):
    for i in range(3):
        j,l = [k for k in range(3) if k!=i]
        if r[j]+r[l]-r[i] > h: return False
    return True


def true_sup(x, h, N=30, nrand=3000, seed=7):
    best = F(-9); br=None
    for i in range(N+1):
        for j in range(N+1):
            for l in range(N+1):
                r=(F(i,N),F(j,N),F(l,N))
                if feas(r,h):
                    v=evec(x,r)
                    if v>best: best,br=v,r
    rnd = random.Random(seed)
    for _ in range(nrand):
        r=tuple(F(rnd.randint(0,1000),1000) for _ in range(3))
        if feas(r,h):
            v=evec(x,r)
            if v>best: best,br=v,r
    return best/C5, br


leaf = {a["kappa"]: a["U_c_float"] for a in cert["bnb_attempts"]}
for k in ["1.68","1.7","1.75","1.8"]:
    x=[F(v) for v in plans[k]["x"]]; h=F(plans[k]["h"])
    psi=2*h-1+h*h*(1-2*h)/3+F(2,81)
    sup, br = true_sup(x,h)
    L = leaf[k]
    print(f"κ={k}: true sup/c={sup:.5f}  leaf B&B U/c={L:.5f}  ψ/c={float(psi):.5f}  "
          f"sup<leaf={sup<L}  leaf<ψ={L<float(psi)}  at {tuple(round(float(z),3) for z in br)}")
