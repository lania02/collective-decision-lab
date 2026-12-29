# -*- coding: utf-8 -*-
"""R13 strict identification: R(t*) = V* (the R7 KKT solution value).

Chain (all exact rational interval arithmetic, no floating point certificate):
  1. Krawczyk certificate on the 6-variable R7 KKT system gives a unique root
     x* in a rational box X of radius 1e-25 around the R10 HP point.
  2. V* = E0A(x*)/5 (since V_F = 5*V_acc, V_acc = V_F*c, c=1/5).
  3. R(t*) is a root of f(t*,V) (exact symbolic identity verified in verify_R.py).
  4. Both V* and R(t*) lie in a tiny interval I_V; f_V(t,V) has a fixed sign on
     X_t x I_V, so f(t*,.) has at most one root in I_V; hence V*=R(t*).
"""
import os, sys, json, time
from fractions import Fraction as Fr
sys.set_int_max_str_digits(0)
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
R7 = os.path.normpath(os.path.join(HERE, r'..\..\round7\vseq_algebra'))
R10 = os.path.normpath(os.path.join(HERE, r'..\..\round10\vseq_algebra'))
sys.path.insert(0, R7)
import kkt_system as K
import cert_kkt_root as CK
Iv = CK.Iv


def eval_poly_interval(coeffs_asc, x):
    """coeffs_asc: list of int/Fr -> interval value at interval x."""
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

    # ---- step 1: rebuild and check Krawczyk certificate ----
    E = [CK.poly_terms(e, syms) for e in K.EQ]
    Jt = [[CK.poly_terms(sp.diff(K.EQ[i], syms[j]), syms) for j in range(6)] for i in range(6)]
    import mpmath as mp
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

    # ---- step 2: V* interval ----
    E0A_terms = CK.poly_terms(K.E0A, syms)
    VF_int = CK.eval_terms(E0A_terms, X)
    V_int = VF_int  # kkt E0A is already V_acc (c=1/5 only used for V_F = 5*V_acc)
    t_int = X[1]
    print('V* interval approx', float(V_int.lo), float(V_int.hi), 'width', float(V_int.hi - V_int.lo))

    # ---- step 3: R(t*) interval ----
    Rj = json.load(open(os.path.join(HERE, 'R_hensel.json'), encoding='utf-8'))
    R = Rj['R']
    Rpoly = [Fr(a, b) for a, b in R]
    Rint = eval_poly_interval(Rpoly, t_int)
    print('R(t*) interval approx', float(Rint.lo), float(Rint.hi), 'width', float(Rint.hi - Rint.lo))

    # ---- step 4: hull and monotonicity of f(t*, .) ----
    Ilo = min(V_int.lo, Rint.lo)
    Ihi = max(V_int.hi, Rint.hi)
    IV = Iv(Ilo, Ihi)
    print('hull width', float(Ihi - Ilo))
    D = json.load(open(os.path.join(HERE, 'f_biv.json'), encoding='utf-8'))
    Fs = [[int(c) for c in row] for row in D['coeffs_V_asc']]  # asc in t, asc in V index
    # f(t,V)=sum_j Fs_j(t) V^j
    def eval_f(tv, Vv, deriv=False):
        vals = [eval_poly_interval(Fs[j], tv) for j in range(len(Fs))]
        if not deriv:
            r = Iv(0)
            for j in range(len(vals) - 1, -1, -1):
                r = r * Vv + vals[j]
            return r
        else:
            r = Iv(0)
            for j in range(len(vals) - 1, 0, -1):
                r = r * Vv + vals[j] * j
            return r
    fV_int = eval_f(t_int, IV, deriv=True)
    print('f_V interval:', float(fV_int.lo), float(fV_int.hi))
    sign_ok = (fV_int.lo > 0) or (fV_int.hi < 0)
    print('f_V fixed sign:', sign_ok)
    assert sign_ok

    out = {
        'inside_krawczyk': True,
        'krawczyk_radius': str(rad),
        't_interval': [str(t_int.lo), str(t_int.hi)],
        'V_star_interval': [str(V_int.lo), str(V_int.hi)],
        'R_interval': [str(Rint.lo), str(Rint.hi)],
        'hull_interval': [str(Ilo), str(Ihi)],
        'fV_interval': [str(fV_int.lo), str(fV_int.hi)],
        'fV_sign': 'positive' if fV_int.lo > 0 else 'negative',
        'V_star_equals_R': bool(sign_ok),
        'elapsed_s': round(time.time() - t0, 2),
    }
    json.dump(out, open(os.path.join(HERE, 'R_identity_cert.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print('WROTE R_identity_cert.json', out['elapsed_s'], 's', flush=True)


if __name__ == '__main__':
    main()