# -*- coding: utf-8 -*-
"""提取细网格 seq LP 的原始策略（float），评估其连续域最坏情况（探测）。"""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
from probe_lp2 import make_worlds, solve_seq

R = make_worlds(0.0125, 0.6)
v, res = solve_seq(R, 0.2, 'global4')
x = res.x
print("grid LP v=", v)

n1, n2, A = 3, 18, 4
idx1 = lambda c1: 1 + c1
def idx2(c1, x1, c2): return 1 + n1 + ((c1*2+x1)*3+c2)
def idx3(c1, x1, c2, x2, a):
    return 1+n1+n2+((((c1*2+x1)*3+c2)*2+x2)*A+a)

root = [x[idx1(c1)] for c1 in range(3)]
node = {}
leaf = {}
for c1 in range(3):
    for x1 in (0,1):
        z2 = [x[idx2(c1,x1,c2)] for c2 in range(3)]
        s = sum(z2)
        node[(c1,x1)] = [z/s if s>1e-9 else 0 for z in z2]
        for c2 in range(3):
            for x2 in (0,1):
                z3 = [x[idx3(c1,x1,c2,x2,a)] for a in range(4)]
                s3 = sum(z3)
                leaf[(c1,x1,c2,x2)] = [z/s3 if s3>1e-9 else 0 for z in z3]

def E_world(r):
    reg = [max(__import__('numpy').array([1-0.2*sum(r),
            0.8+0.2*(r[0]-r[1]-r[2]), 0.8+0.2*(r[1]-r[0]-r[2]),
            0.8+0.2*(r[2]-r[0]-r[1])])) - a for a in
           [1-0.2*sum(r), 0.8+0.2*(r[0]-r[1]-r[2]),
            0.8+0.2*(r[1]-r[0]-r[2]), 0.8+0.2*(r[2]-r[0]-r[1])]]
    E = 0.0
    for c1 in range(3):
        if root[c1] < 1e-9: continue
        for x1 in (0,1):
            q1 = r[c1] if x1==1 else 1-r[c1]
            for c2 in range(3):
                p2 = node[(c1,x1)][c2]
                if p2 < 1e-9: continue
                for x2 in (0,1):
                    q2 = r[c2] if x2==1 else 1-r[c2]
                    pa = leaf[(c1,x1,c2,x2)]
                    er = sum(pa[a]*reg[a] for a in range(4))
                    E += root[c1]*q1*p2*q2*er
    return E

# 扫描网格 + 随机
rng = np.random.default_rng(1)
S = rng.random((300000,3))
ok = np.ones(len(S), bool)
for i in range(3):
    j,l = [k for k in range(3) if k!=i]
    ok &= (0.8+0.2*(S[:,i]-S[:,j]-S[:,l])) >= 0.6-1e-12
S = S[ok]
vals = np.array([E_world(tuple(r)) for r in S])
i = int(np.argmax(vals))
print("random max=%.8f at %s" % (vals[i], tuple(round(x,4) for x in S[i])))
gv = np.array([E_world(tuple(r)) for r in R[::20]])
j = int(np.argmax(gv))
print("grid  max=%.8f at %s" % (gv[j], tuple(round(x,4) for x in R[::20][j])))

# 导出策略表
out = dict(root=root,
           node={f"{k[0]},{k[1]}": v for k,v in node.items()},
           leaf={f"{k[0]},{k[1]},{k[2]},{k[3]}": v for k,v in leaf.items()})
with open(os.path.join(HERE,'primal_float.json'),'w',encoding='utf-8') as f:
    json.dump(out, f, indent=1)
print("saved primal_float.json")
