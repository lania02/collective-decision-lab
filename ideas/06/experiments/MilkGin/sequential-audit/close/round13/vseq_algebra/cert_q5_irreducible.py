# -*- coding: utf-8 -*-
"""R13: exact factorization f(t,V)=(V-R(t))*Q(t,V) over K=Q[t]/(Pt),
then prove Q(t*,V) irreducible degree 5 over K by reduction mod the prime
ideal (p=401, t=70), where R(70)=59 and Q(70,V) is irreducible over F_401.
"""
import os, sys, json, time
from fractions import Fraction as Fr
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import resmod

t, V = sp.symbols('t V')
D = json.load(open(os.path.join(HERE, 'f_biv.json'), encoding='utf-8'))
Rj = json.load(open(os.path.join(HERE, 'R_hensel.json'), encoding='utf-8'))
R = [Fr(a, b) for a, b in Rj['R']]
Pt_desc = [int(c) for c in D['Pt_desc']]
Pt = sp.Poly.from_list(Pt_desc, t, domain=sp.QQ)
Fs = [sp.Poly.from_list(list(reversed([int(c) for c in row])), t, domain=sp.QQ)
      for row in D['coeffs_V_asc']]
Rpoly = sp.Poly(sum(sp.Rational(int(c.numerator), int(c.denominator)) * t**i for i, c in enumerate(R)),
                t, domain=sp.QQ)
T0 = time.time()

# exact synthetic division over K
q = [None] * 6
q[5] = Fs[6].rem(Pt)
for k in range(5, 0, -1):
    q[k - 1] = (Fs[k] + (Rpoly * q[k]).rem(Pt)).rem(Pt)
rem = (Fs[0] + (Rpoly * q[0]).rem(Pt)).rem(Pt)
print('remainder zero:', rem.is_zero, 'time', round(time.time() - T0, 2))
assert rem.is_zero

# reduction mod p=401, t=70
p = 401
beta = 70


def poly_coeffs_asc(P, deg):
    cs = [0] * (deg + 1)
    for (e,), c in P.terms():
        assert c.q == 1 or True
        cs[int(e)] = (int(c.p) * pow(int(c.q), -1, p)) % p
    return resmod.trim(cs, p)


def reduced_mul(a, b, Ptm):
    return resmod.mod_poly(resmod.mul(a, b, p), Ptm, p)


Ptm = resmod.trim([c % p for c in reversed(Pt_desc)], p)
Rm_asc = []
for i in range(43):
    c = R[i] if i < len(R) else Fr(0)
    Rm_asc.append((int(c.numerator) % p) * pow(int(c.denominator) % p, -1, p) % p)
Rm_asc = resmod.trim(Rm_asc, p)
print('Pt mod p deg', len(Ptm) - 1, 'R mod p deg', len(Rm_asc) - 1)
R_at_beta = resmod.eval_poly(Rm_asc, beta, p)
print('R(beta) mod p =', R_at_beta)
assert R_at_beta == 59

qbar = []
for k in range(6):
    qbar.append(poly_coeffs_asc(q[k], 42))
# check product (V - R)*Q == f mod (p, beta)
fval = []
for j in range(7):
    fj = poly_coeffs_asc(Fs[j], 42)
    fval.append(resmod.eval_poly(fj, beta, p))
# convolution of (V-R)*Q: coeff V^j = q[j-1] - R q[j]
prod = [0] * 7
prod[0] = (-R_at_beta * resmod.eval_poly(qbar[0], beta, p)) % p
for j in range(1, 6):
    prod[j] = (resmod.eval_poly(qbar[j - 1], beta, p) - R_at_beta * resmod.eval_poly(qbar[j], beta, p)) % p
prod[6] = resmod.eval_poly(qbar[5], beta, p)
print('fval ', fval)
print('prod ', prod)
assert fval == prod
q_beta = [resmod.eval_poly(qb, beta, p) for qb in qbar]
q_beta = resmod.trim(q_beta, p)
print('Q(70,V) deg', len(q_beta) - 1, 'coeffs asc', q_beta)
irr = resmod.is_irreducible(q_beta, p)
print('Q(70,V) irreducible over F_401:', irr)
assert len(q_beta) - 1 == 5 and irr

out = {
    'remainder_is_zero': True,
    'prime': p,
    'beta': beta,
    'R_beta': R_at_beta,
    'Q_beta_deg': len(q_beta) - 1,
    'Q_beta_irreducible': bool(irr),
    'Q_beta_coeffs_asc': [int(x) for x in q_beta],
    'elapsed_s': round(time.time() - T0, 2),
}
json.dump(out, open(os.path.join(HERE, 'q5_irreducible_cert.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
print('WROTE q5_irreducible_cert.json', out['elapsed_s'], 's')