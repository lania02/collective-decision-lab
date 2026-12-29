# -*- coding: utf-8 -*-
"""对称顺序策略的期望悔损 E(r)（float，探测用）。

策略（按相对类标签 i=首审类，j/l=另两类）：
  根：三类均匀；x1=1 -> 复审同类 i；x1=0 -> 在另两类中均匀选一个。
  S1 (x1=1, 同类, x2=1) -> J_i
  S2 (x1=1, 同类, x2=0) -> q·J_j + (1-q)·J_l
  S3 (x1=0, 他类 j, x2=1) -> J_j
  S4 (x1=0, 他类 j, x2=0) -> p·MAJ + (1-p)·J_l
"""
import numpy as np

C = 0.2


def accs(r):
    x, y, z = r
    return [1 - C*(x+y+z),
            1 - C + C*(x-y-z),
            1 - C + C*(y-x-z),
            1 - C + C*(z-x-y)]


def regrets(r):
    a = accs(r)
    best = max(a)
    return [best - v for v in a]


def E_world(r, p, q):
    x, y, z = r
    regM, reg1, reg2, reg3 = regrets(r)
    # c1=1
    t1 = x*(x*reg1 + (1-x)*(q*reg2 + (1-q)*reg3))
    t2 = (1-x)/2*(y*reg2 + (1-y)*(p*regM + (1-p)*reg3)
                   + z*reg3 + (1-z)*(p*regM + (1-p)*reg2))
    E1 = t1 + t2
    # c1=2
    t1 = y*(y*reg2 + (1-y)*(q*reg1 + (1-q)*reg3))
    t2 = (1-y)/2*(x*reg1 + (1-x)*(p*regM + (1-p)*reg3)
                   + z*reg3 + (1-z)*(p*regM + (1-p)*reg1))
    E2 = t1 + t2
    # c1=3
    t1 = z*(z*reg3 + (1-z)*(q*reg1 + (1-q)*reg2))
    t2 = (1-z)/2*(x*reg1 + (1-x)*(p*regM + (1-p)*reg2)
                   + y*reg2 + (1-y)*(p*regM + (1-p)*reg1))
    E3 = t1 + t2
    return (E1 + E2 + E3)/3


def worst(R, p, q):
    vals = np.array([E_world(tuple(r), p, q) for r in R])
    i = int(np.argmax(vals))
    return vals[i], tuple(R[i])


if __name__ == '__main__':
    import os, sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from probe_lp2 import make_worlds
    R = make_worlds(0.025, 0.6)
    for p, q in [(0.59, 0.94), (0.5, 0.5), (0.0, 0.5), (0.59, 0.5), (0.4, 0.8)]:
        v, r = worst(R, p, q)
        print(f"p={p} q={q} grid max={v:.8f} at {tuple(round(x,4) for x in r)}")
