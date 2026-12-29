# -*- coding: utf-8 -*-
"""R14 探针：重建 R1p(t,s) 并提取 L_t=F_p[t]/(Pt) 内的 s 线性根。"""
import os, sys, json, time
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
R7 = os.path.join(EXP, 'close', 'round7', 'vseq_algebra')
R10 = os.path.join(EXP, 'close', 'round10', 'vseq_algebra')
R11 = os.path.join(EXP, 'close', 'round11', 'vseq_algebra')
MIN = os.path.join(EXP, 'close', 'minpoly')
sys.path.insert(0, R7); sys.path.insert(0, MIN); sys.path.insert(0, R11)
import modpoly as mpmod
import vfield as vf
from kkt_system import E0A, gA_x, gB_t, gB_s, F_m, F_n, xA, t, s, m, n, lam

t0 = time.time()
def cm(e, q):
    return sp.Poly(e, m, n).coeff_monomial(q)

A = sp.Matrix([[cm(e, q) for q in (m, n)] for e in (gA_x, gB_t)])
b = sp.Matrix([-sp.Poly(e, m, n).coeff_monomial(1) for e in (gA_x, gB_t)])
mn = A.inv() * b
sub_mn = {m: mn[0], n: mn[1]}
lam_sol = sp.solve(F_m, lam)[0]
Fn_num, _ = sp.fraction(sp.together(F_n.subs(lam, lam_sol).subs(sub_mn)))
fac = sp.factor_list(Fn_num)[1]
H = [x for x, _ in fac if x not in (xA - 1, 2*xA - 1)][0]
Gs_num, _ = sp.fraction(sp.together(gB_s.subs(sub_mn)))
R1q = sp.expand(sp.resultant(H, Gs_num, xA))
R1p = sp.Poly(R1q, t, s)
q, rem = sp.div(R1p, sp.Poly(t - s, t, s))
if rem == 0: R1p = q
print('R1p deg_t', R1p.degree(t), 'deg_s', R1p.degree(s), 'time', round(time.time()-t0, 2), flush=True)
# save R1p
coeffs = {}
for (i, j), c in R1p.as_dict().items():
    coeffs[f'{i},{j}'] = str(c)
json.dump({'deg_t': R1p.degree(t), 'deg_s': R1p.degree(s), 'coeffs': coeffs, 'time': round(time.time()-t0,2)},
          open(os.path.join(HERE, 'R1p.json'), 'w', encoding='utf-8'))

jr10 = json.load(open(os.path.join(R10, 'vseq_r10.json'), encoding='utf-8'))
Pt_desc = [int(c) for c in jr10['audit']['t']['coeffs_desc']]
p = int(sys.argv[1]) if len(sys.argv) > 1 else 421
ext = vf.ExtF([c % p for c in reversed(Pt_desc)], p)
# R1p as list in s: each coefficient polynomial in t reduced mod Pt
maxj = R1p.degree(s)
R1_lv = []
dd = R1p.as_dict()
for j in range(maxj + 1):
    ci = {i: c for (i, jj), c in dd.items() if jj == j}
    if not ci:
        R1_lv.append([0]); continue
    asc = [0]*(max(ci)+1)
    for i, c in ci.items():
        cc = sp.Rational(c)
        asc[i] = (int(cc.p) * pow(int(cc.q), -1, p)) % p
    R1_lv.append(ext.reduce(asc))
print('R1p(β,s) deg', vf.pdeg(R1_lv), flush=True)
# DDA h1 and root extraction
cur = [[0], [1]]
for _ in range(ext.deg):
    cur = vf.pfrob(cur, R1_lv, ext)
h1 = vf.pgcd(R1_lv, vf.psub(cur, [[0], [1]], ext), ext)
print('h1 deg', vf.pdeg(h1), 'time', round(time.time()-t0,2), flush=True)
parts = vf.cz_split_L(h1, ext, n_tries=60) if vf.pdeg(h1) > 1 else [h1]
roots = []
for fct in parts:
    if len(fct) <= 1:
        continue
    a, bb = fct[-1], fct[0]
    r = ext.mul(ext.mul(bb, [p - 1]), ext.inv(a))
    roots.append([int(c) for c in r])
print('roots', len(roots), 'time', round(time.time()-t0,2), flush=True)
out = {'p': p, 'R1p_deg_t': R1p.degree(t), 'R1p_deg_s': R1p.degree(s),
       'h1_deg': vf.pdeg(h1), 'roots': roots, 'elapsed_s': round(time.time()-t0,2)}
json.dump(out, open(os.path.join(HERE, f's_roots_{p}.json'), 'w', encoding='utf-8'))
for r in roots:
    print('root len', len(r), r[:8])
print('elapsed', out['elapsed_s'])