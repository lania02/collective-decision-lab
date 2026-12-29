# -*- coding: utf-8 -*-
"""R14: independently verify the K-field tuple in kkt_field.json satisfies all
six R7 KKT equations exactly in K=QQ[t]/(Pt)."""
import os, sys, json, time
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
R7 = os.path.join(EXP, 'close', 'round7', 'vseq_algebra')
sys.path.insert(0, R7)
import kkt_system as K
from kkt_system import SYMS, t

D = json.load(open(os.path.join(HERE, 'f_biv.json'), encoding='utf-8'))
Pt = sp.Poly.from_list([int(c) for c in D['Pt_desc']], t, domain=sp.QQ)
F = json.load(open(os.path.join(HERE, 'kkt_field.json'), encoding='utf-8'))['x_polys']
polys = {}
for name, pairs in F.items():
    coeffs = [sp.Rational(int(a), int(b)) for a, b in pairs]
    polys[name] = sp.Poly(sum(coeffs[i] * t**i for i in range(len(coeffs))), t, domain=sp.QQ)
# t itself
polys['t'] = sp.Poly(t, t, domain=sp.QQ)


def K_mul(a, b): return (a * b).rem(Pt)
def K_add(a, b): return (a + b).rem(Pt)


def eval_expr_in_K(expr):
    P = sp.Poly(sp.expand(expr), *SYMS, domain=sp.QQ)
    powers = {}
    for v in SYMS:
        pv = polys[str(v)]
        arr = [sp.Poly(1, t, domain=sp.QQ)]
        for _ in range(P.degree(v)):
            arr.append(K_mul(arr[-1], pv))
        powers[v] = arr
    res = sp.Poly(0, t, domain=sp.QQ)
    for exps, c in P.terms():
        term = sp.Poly(c, t, domain=sp.QQ)
        for v, e in zip(SYMS, exps):
            if e:
                term = K_mul(term, powers[v][e])
        res = K_add(res, term)
    return res


t0 = time.time()
checks = []
for idx, e in enumerate(K.EQ):
    r = eval_expr_in_K(e)
    checks.append(bool(r.is_zero))
    print('EQ', idx, 'zero', r.is_zero, round(time.time() - t0, 2), flush=True)
degrees = {}
for name in ('xA', 's', 'm', 'n', 'lam'):
    pairs = F[name]
    nz = [i for i, (a, b) in enumerate(pairs) if int(a) != 0]
    degrees[name] = max(nz) if nz else -1
    print('poly degree in t', name, degrees[name], flush=True)
out = {'all_EQ_zero': all(checks), 'EQ_zero': checks,
       'poly_degrees_in_t': degrees,
       'all_degree_42_nonconstant': all(d == 42 for d in degrees.values()),
       'elapsed_s': round(time.time() - t0, 2)}
json.dump(out, open(os.path.join(HERE, 'verify_kkt_field.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
print('all_EQ_zero', out['all_EQ_zero'], 'elapsed', out['elapsed_s'])