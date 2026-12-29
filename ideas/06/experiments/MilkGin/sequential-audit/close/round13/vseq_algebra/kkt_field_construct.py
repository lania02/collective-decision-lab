# -*- coding: utf-8 -*-
"""R14: construct explicit K-field expressions for xA, s, m, n, lam as rational
functions of t modulo Pt, and verify all six R7 KKT equations vanish exactly.
S(t) is taken from S_hensel.json (verified by verify_S.py).
"""
import os, sys, json, time
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
R7 = os.path.join(EXP, 'close', 'round7', 'vseq_algebra')
sys.path.insert(0, R7)
import kkt_system as K
from kkt_system import E0A, gA_x, gB_t, gB_s, F_m, F_n, xA, t, s, m, n, lam, SYMS

D = json.load(open(os.path.join(HERE, 'f_biv.json'), encoding='utf-8'))
Pt = sp.Poly.from_list([int(c) for c in D['Pt_desc']], t, domain=sp.QQ)
S0 = json.load(open(os.path.join(HERE, 'S_hensel.json'), encoding='utf-8'))['S']
S = sp.Poly(sum(sp.Rational(a, b) * t**i for i, (a, b) in enumerate(S0)), t, domain=sp.QQ)


def to_K(expr_ts):
    e = sp.expand(expr_ts.subs(s, S.as_expr()))
    return sp.Poly(e, t, domain=sp.QQ).rem(Pt)


def K_inv(a):
    if a.is_zero:
        raise ZeroDivisionError
    try:
        inv = sp.invert(a.as_expr(), Pt.as_expr())
        return sp.Poly(sp.expand(inv), t, domain=sp.QQ).rem(Pt)
    except Exception:
        gg, aa, bb = sp.gcdex(a.as_expr(), Pt.as_expr())
        # aa*a + bb*Pt = gg; invert gg
        inv = sp.cancel(aa / gg)
        return sp.Poly(sp.expand(inv), t, domain=sp.QQ).rem(Pt)


def K_mul(a, b): return (a * b).rem(Pt)
def K_add(a, b): return (a + b).rem(Pt)
def K_sub(a, b): return (a - b).rem(Pt)
def K_div(a, b): return K_mul(a, K_inv(b))


t0 = time.time()
# H linear in xA
def cm(e, q):
    return sp.Poly(e, m, n).coeff_monomial(q)

A2 = sp.Matrix([[cm(e, q) for q in (m, n)] for e in (gA_x, gB_t)])
b2 = sp.Matrix([-sp.Poly(e, m, n).coeff_monomial(1) for e in (gA_x, gB_t)])
mn = A2.inv() * b2
sub_mn = {m: mn[0], n: mn[1]}
lam_sol = sp.solve(F_m, lam)[0]
Fn_num, _ = sp.fraction(sp.together(F_n.subs(lam, lam_sol).subs(sub_mn)))
fac = sp.factor_list(Fn_num)[1]
H = [x for x, _ in fac if x not in (xA - 1, 2*xA - 1)][0]
print('symbolic rebuild', round(time.time()-t0,2), 's', flush=True)
PH = sp.Poly(sp.expand(H), xA, domain=sp.EX)
print('H xA-degree', PH.degree(), flush=True)
assert PH.degree() == 1
H_expr = sp.expand(H)
h1_ts = H_expr.coeff(xA, 1)
h0_ts = H_expr.subs(xA, 0)
print('h1 degree in t,s', sp.Poly(h1_ts, t, s).total_degree(), 'h0', sp.Poly(h0_ts, t, s).total_degree(), flush=True)
h1 = to_K(h1_ts)
h0 = to_K(h0_ts)
print('h1,h0 in K done', round(time.time()-t0,2), 's', flush=True)
XA = K_mul(K_sub(sp.Poly(0,t), h0), K_inv(h1))
print('XA degree', XA.degree(), 'done', round(time.time()-t0,2), flush=True)

# now substitute xA=XA, s=S into A2,b2 to get m,n
def subst_ts_xa(expr):
    e = sp.expand(expr.subs({xA: XA.as_expr(), s: S.as_expr()}))
    return sp.Poly(e, t, domain=sp.QQ).rem(Pt)

a11 = subst_ts_xa(A2[0,0]); a12 = subst_ts_xa(A2[0,1])
a21 = subst_ts_xa(A2[1,0]); a22 = subst_ts_xa(A2[1,1])
bb1 = subst_ts_xa(b2[0]); bb2 = subst_ts_xa(b2[1])
det = K_sub(K_mul(a11, a22), K_mul(a12, a21))
print('det inv', round(time.time()-t0,2), 's', flush=True)
M = K_div(K_sub(K_mul(bb1, a22), K_mul(a12, bb2)), det)
N = K_div(K_sub(K_mul(a11, bb2), K_mul(bb1, a21)), det)
print('M,N done', round(time.time()-t0,2), 's', flush=True)

# lambda from F_m
PFm = sp.Poly(F_m, lam, t, s, m, n, xA)
# simply substitute m=M,n=N,xA=XA,s=S into coefficients; F_m is linear in lam
Fm0_expr = sp.Poly(F_m, lam).coeff_monomial(1) * 0  # placeholder
# use coefficient extraction in lam by substituting lam=0/1 difference
fm0 = sp.Poly(sp.expand(F_m.subs(lam, 0)).subs({xA: XA.as_expr(), s: S.as_expr(), m: M.as_expr(), n: N.as_expr()}),
              t, domain=sp.QQ).rem(Pt)
fm1 = sp.Poly(sp.expand(F_m.subs(lam, 1)).subs({xA: XA.as_expr(), s: S.as_expr(), m: M.as_expr(), n: N.as_expr()}),
              t, domain=sp.QQ).rem(Pt)
fm1 = K_sub(fm1, fm0)  # coefficient of lam: F_m(1)-F_m(0)
LAM = K_mul(K_sub(sp.Poly(0,t), fm0), K_inv(fm1))
print('LAM done', round(time.time()-t0,2), 's', flush=True)

vals = {xA: XA, t: sp.Poly(t, t, domain=sp.QQ), s: S, m: M, n: N, lam: LAM}
# verify all KKT equations in K by evaluating polynomial terms over ring ops
def eval_expr_in_K(expr):
    P = sp.Poly(sp.expand(expr), *SYMS, domain=sp.QQ)
    res = sp.Poly(0, t, domain=sp.QQ)
    # multiply variable powers ring-wise
    powers = {}
    for v in SYMS:
        pv = vals[v]
        arr = [sp.Poly(1, t, domain=sp.QQ)]
        maxd = P.degree(v)
        for _ in range(maxd):
            arr.append(K_mul(arr[-1], pv))
        powers[v] = arr
    for exps, c in P.terms():
        term = sp.Poly(c, t, domain=sp.QQ)
        for v, e in zip(SYMS, exps):
            if e:
                term = K_mul(term, powers[v][e])
        res = K_add(res, term)
    return res

checks = []
for idx, e in enumerate(K.EQ):
    r = eval_expr_in_K(e)
    checks.append(bool(r.is_zero))
    print('EQ', idx, 'zero', r.is_zero, 'time', round(time.time()-t0,2), flush=True)
print('all EQ zero', all(checks))

# interval widths at t* KKT box (quick float via fractions)
from fractions import Fraction as Fr
sys.set_int_max_str_digits(0)
sys.path.insert(0, HERE)
import cert_kkt_root as CK, cert_R_identify as CI
rad = Fr(1, 10**25)
tr = Fr('29283146582607599337251205789') / Fr(10**29)
t_int = CK.Iv(tr - rad, tr + rad)
widths = {}
for name, P in [('xA', XA), ('s', S), ('m', M), ('n', N), ('lam', LAM)]:
    cs = []
    for i in range(P.degree()+1 if not P.is_zero else 1):
        c = sp.Rational(P.coeff_monomial(t**i)) if not P.is_zero else sp.Rational(0)
        cs.append(Fr(int(c.p), int(c.q)))
    val = CI.eval_poly_interval(cs, t_int)
    # represent center and width
    widths[name] = [str(val.lo), str(val.hi)]
    print('interval', name, 'width', float(val.hi - val.lo), 'center~', float((val.lo+val.hi)/2), flush=True)

def poly_to_pairs(P):
    out = []
    for i in range(43):
        c = P.coeff_monomial(t**i) if not P.is_zero else sp.Rational(0)
        out.append([int(c.p), int(c.q)])
    return out

out = {
    'desc': 'x = P_x(t) mod Pt, exact K-field expressions; t is the class of t',
    'all_EQ_zero': bool(all(checks)),
    'EQ_zero': checks,
    'x_polys': {name: poly_to_pairs(P) for name, P in [('xA', XA), ('s', S), ('m', M), ('n', N), ('lam', LAM)]},
    'intervals': widths,
    'elapsed_s': round(time.time() - t0, 2),
}
json.dump(out, open(os.path.join(HERE, 'kkt_field.json'), 'w', encoding='utf-8'), ensure_ascii=False)
print('WROTE kkt_field.json', out['elapsed_s'], 's')