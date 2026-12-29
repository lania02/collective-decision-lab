# -*- coding: utf-8 -*-
"""数值诊断：Fraction 计划多项式 vs numpy E_vec；true sup vs 4-chamber 原始包络。"""
import os, sys, json
import numpy as np
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP)
sys.path.insert(0, HERE)
import polys, exact_static as es

C = 0.2
PAIRS = [(0, 1, 2), (0, 2, 1), (1, 2, 0)]


def acc_vec(r):
    r1, r2, r3 = r[:, 0], r[:, 1], r[:, 2]
    return np.stack([1 - C*(r1+r2+r3),
        1-C+C*(r1-r2-r3), 1-C+C*(r2-r1-r3), 1-C+C*(r3-r1-r2)], axis=1)


def E_vec(r, x):
    a, b, c, d, e, f, g, y, p, q = x
    A = acc_vec(r); reg = A.max(1, keepdims=True) - A
    tot = np.zeros(len(r))
    for (i, j, k) in PAIRS:
        xi, xj = r[:, i], r[:, j]
        p00 = (1-xi)*(1-xj); p01 = (1-xi)*xj
        p10 = xi*(1-xj); p11 = xi*xj
        A10 = a*reg[:,1+i]+b*reg[:,1+j]+c*reg[:,1+k]+d*reg[:,0]
        A01 = a*reg[:,1+j]+b*reg[:,1+i]+c*reg[:,1+k]+d*reg[:,0]
        A11 = e*.5*(reg[:,1+i]+reg[:,1+j])+f*reg[:,1+k]+g*reg[:,0]
        A00 = y*.5*(reg[:,1+i]+reg[:,1+j])+p*reg[:,1+k]+q*reg[:,0]
        tot += p10*A10+p01*A01+p11*A11+p00*A00
    return tot/3


def feasible(r, h):
    r = np.asarray(r, dtype=float)
    return (np.all(r >= 0) and np.all(r <= 1) and
            max(1-r[0]+r[1]+r[2], 1-r[1]+r[0]+r[2], 1-r[2]+r[0]+r[1]) <= 1+h+1e-9)


def gen_grid(h, N=34, seed=0):
    rng = np.random.default_rng(seed)
    g = np.linspace(0, 1, N+1)
    pts = []
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        for a in g:
            for b in g:
                c = a + b - h
                if -1e-12 <= c <= 1+1e-12:
                    r = [0, 0, 0]; r[j]=a; r[l]=b; r[i]=c
                    if feasible(r, h): pts.append(r)
    for _ in range(4000):
        r = rng.uniform(0, 1, 3)
        if feasible(r, h): pts.append(r.tolist())
    return np.array(sorted({tuple(np.round(x, 9)) for x in pts}))


def main():
    plans = json.load(open(os.path.join(HERE, "..", "..", "round6", "static_window",
                       "witness_cutplane.json"), encoding="utf-8"))
    for k in ["1.7", "1.75", "1.8"]:
        x = plans[k]["x"]; h = float(plans[k]["h"])
        G = gen_grid(h)
        Ev = E_vec(G, x)
        # Fraction 多项式：按真实 argmax 取值
        Pol = [polys.plan_poly(am, x) for am in range(4)]
        Amax = acc_vec(G).argmax(1)
        Ef = np.array([float(polys.evaluate(Pol[Amax[t]], G[t])) for t in range(len(G))])
        raw = np.array([max(float(polys.evaluate(Pol[am], G[t])) for am in range(4))
                         for t in range(len(G))])
        print(f"κ={k} h={h:.3f} n={len(G)}  true_max={Ev.max()/C:.6f} "
              f"Fmax={Ef.max()/C:.6f} raw4max={raw.max()/C:.6f} "
              f"ψ={plans[k]['psi']:.6f}")


if __name__ == "__main__":
    main()
