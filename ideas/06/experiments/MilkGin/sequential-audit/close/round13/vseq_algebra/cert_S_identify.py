# -*- coding: utf-8 -*-
"""R14 strict identification: S(t*)=s*.

Precondition (verified separately): R1p(t,S(t))≡0 mod Pt (verify_S.py) and
Krawczyk certificate isolates the R7 KKT root in a rational box X.
Both S(t*) and s* are roots of R1p(t*,s).  On X_t x I_s (hull of S(t*) interval
and the KKT s-interval), dR1p/ds has fixed sign, hence at most one root in I_s,
so S(t*)=s*.  All arithmetic is exact Fraction interval arithmetic.
"""
import os, sys, json, time
from fractions import Fraction as Fr
sys.set_int_max_str_digits(0)
import sympy as sp
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
R7 = os.path.normpath(os.path.join(HERE, r'..\..\round7\vseq_algebra'))
R10 = os.path.normpath(os.path.join(HERE, r'..\..\round10\vseq_algebra'))
sys.path.insert(0, R7)
import kkt_system as K
import cert_kkt_root as CK
import cert_R_identify as CI
Iv = CK.Iv


def eval_poly_interval(coeffs_asc, x):
    r = Iv(0)
    for c in reversed(coeffs_asc):
        r = r * x + Iv(Fr(c) if not isinstance(c, Fr) else c)
    return r


def main():
    t0 = time.time()
    jr = json.load(open(os.path.join(R10, 'vseq_r10.json'), encoding='utf-8'))
    hp = jr['kkt_hp']
    names = [str(q) for q in K.SYMS]
    x0 = [Fr(hp[n]) for n in names]
    rad = Fr(1, 10 ** 25)
    X = [Iv(x - rad, x + rad) for x in x0]
    env0 = [Iv(x) for x in x0]
    syms = K.SYMS
    # rebuild Krawczyk certificate (fast) to ensure X is certified
    E = [CK.poly_terms(e, syms) for e in K.EQ]
    Jt = [[CK.poly_terms(sp.diff(K.EQ[i], syms[j]), syms) for j in range(6)] for i in range(6)]
    mp.mp.dps = 60
    Jn = mp.matrix(6, 6)
    for i in range(6):
        for j in range(6):
            v = CK.eval_terms(Jt[i][j], env0)
            Jn[i, j] = mp.mpf(int(v.lo.numerator)) / mp.mpf(int(v.lo.denominator))
    Yn = Jn ** -1
    D = 10 ** 15
    Y = [[Fr(int(mp.nint(Yn[i, j] * D)), D) for j in range(6)] for i in range(6)]
    delta = [Iv(-rad, rad) for _ in range(6)]
    Fx0 = [CK.eval_terms(E[i], env0) for i in range(6)]
    JX = [[CK.eval_terms(Jt[i][j], X) for j in range(6)] for i in range(6)]
    A = [[Iv(0) for _ in range(6)] for _ in range(6)]
    for i in range(6):
        for j in range(6):
            s = Iv(0)
            for k in range(6):
                if Y[i][k]:
                    s = s + JX[k][j] * Y[i][k]
            A[i][j] = Iv(Fr(1) if i == j else Fr(0)) - s
    KF = CK.interval_apply_const(Y, Fx0)
    Kint = []
    for i in range(6):
        s = Iv(0)
        for j in range(6):
            s = s + A[i][j] * delta[j]
        Kint.append(Iv(x0[i]) - KF[i] + s)
    inside = all(Kint[i].lo > X[i].lo and Kint[i].hi < X[i].hi for i in range(6))
    print('Krawczyk inside:', inside)
    assert inside

    # S(t*) interval and KKT s* interval
    t_int = X[1]
    s_kkt_int = X[2]
    Sj = json.load(open(os.path.join(HERE, 'S_hensel.json'), encoding='utf-8'))['S']
    S = [Fr(a, b) for a, b in Sj]
    Sint = eval_poly_interval(S, t_int)
    print('S(t*) interval width', float(Sint.hi - Sint.lo), 'overlap KKT s', not (Sint.hi < s_kkt_int.lo or Sint.lo > s_kkt_int.hi))
    Ilo = min(Sint.lo, s_kkt_int.lo)
    Ihi = max(Sint.hi, s_kkt_int.hi)
    I_S = Iv(Ilo, Ihi)

    # R1p and dR1p/ds interval on X_t x I_S
    R1j = json.load(open(os.path.join(HERE, 'R1p.json'), encoding='utf-8'))
    deg_t, deg_s = R1j['deg_t'], R1j['deg_s']
    coeffs = [[0] * (deg_t + 1) for _ in range(deg_s + 1)]
    for key, v in R1j['coeffs'].items():
        i, j = map(int, key.split(','))
        coeffs[j][i] = int(v)
    vals = [eval_poly_interval(coeffs[j], t_int) for j in range(deg_s + 1)]
    # value and derivative wrt s by Horner
    Rval = Iv(0)
    for j in range(deg_s, -1, -1):
        Rval = Rval * I_S + vals[j]
    Rd = Iv(0)
    for j in range(deg_s, 0, -1):
        Rd = Rd * I_S + vals[j] * j
    print('R1p on box contains zero:', Rval.lo <= 0 <= Rval.hi)
    print('dR1p/ds interval:', float(Rd.lo), float(Rd.hi))
    sign_ok = (Rd.lo > 0) or (Rd.hi < 0)
    print('dR1p/ds fixed sign:', sign_ok)
    assert sign_ok

    out = {
        'inside_krawczyk': True,
        't_interval': [str(t_int.lo), str(t_int.hi)],
        'S_interval': [str(Sint.lo), str(Sint.hi)],
        'KKT_s_interval': [str(s_kkt_int.lo), str(s_kkt_int.hi)],
        'hull_interval': [str(Ilo), str(Ihi)],
        'R1p_interval': [str(Rval.lo), str(Rval.hi)],
        'dR1p_ds_interval': [str(Rd.lo), str(Rd.hi)],
        'dR1p_ds_sign': 'positive' if Rd.lo > 0 else 'negative',
        'S_equals_s_star': bool(sign_ok),
        'elapsed_s': round(time.time() - t0, 2),
    }
    json.dump(out, open(os.path.join(HERE, 'S_identity_cert.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print('WROTE S_identity_cert.json', out['elapsed_s'], 's')


if __name__ == '__main__':
    main()