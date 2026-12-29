# -*- coding: utf-8 -*-
"""R14 strict identification of the K-field tuple with the KKT root x*.

- Small Krawczyk box radius 1e-25 and large box radius 1e-3 around HP point
  are both certified (K(X) subset int(X)).
- The K-field tuple (xA(t),t,s(t),m(t),n(t),lam(t)) satisfies KKT exactly and,
  evaluated on the small t interval, lies strictly inside the large box.
- By uniqueness in the large box, the tuple equals the KKT root x*, hence all
  six coordinates lie in K=QQ(t*).
All interval arithmetic is exact Fraction.
"""
import os, sys, json, time, math
from fractions import Fraction as Fr
sys.set_int_max_str_digits(0)
import sympy as sp
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
R7 = os.path.join(EXP, 'close', 'round7', 'vseq_algebra')
R10 = os.path.join(EXP, 'close', 'round10', 'vseq_algebra')
sys.path.insert(0, R7)
sys.path.insert(0, HERE)
import kkt_system as K
import cert_kkt_root as CK
import cert_R_identify as CI
Iv = CK.Iv


def krawczyk(rad, x0, E, Jt, Y, Fx0):
    X = [Iv(x - rad, x + rad) for x in x0]
    delta = [Iv(-rad, rad) for _ in range(6)]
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
    maxw = max(Kint[i].hi - Kint[i].lo for i in range(6))
    return inside, maxw, Kint, X


def main():
    t0 = time.time()
    jr = json.load(open(os.path.join(R10, 'vseq_r10.json'), encoding='utf-8'))
    hp = jr['kkt_hp']
    names = [str(q) for q in K.SYMS]
    x0 = [Fr(hp[n]) for n in names]
    syms = K.SYMS
    E = [CK.poly_terms(e, syms) for e in K.EQ]
    Jt = [[CK.poly_terms(sp.diff(K.EQ[i], syms[j]), syms) for j in range(6)] for i in range(6)]
    mp.mp.dps = 60
    env0 = [Iv(x) for x in x0]
    Jn = mp.matrix(6, 6)
    for i in range(6):
        for j in range(6):
            v = CK.eval_terms(Jt[i][j], env0)
            Jn[i, j] = mp.mpf(int(v.lo.numerator)) / mp.mpf(int(v.lo.denominator))
    Yn = Jn ** -1
    D = 10 ** 15
    Y = [[Fr(int(mp.nint(Yn[i, j] * D)), D) for j in range(6)] for i in range(6)]
    Fx0 = [CK.eval_terms(E[i], env0) for i in range(6)]

    inside_small, maxw_small, _, Xsmall = krawczyk(Fr(1, 10**25), x0, E, Jt, Y, Fx0)
    inside_large, maxw_large, _, Xlarge = krawczyk(Fr(1, 1000), x0, E, Jt, Y, Fx0)
    print('small inside', inside_small, 'maxw', float(maxw_small))
    print('large inside', inside_large, 'maxw', float(maxw_large))
    assert inside_small and inside_large

    # exact t interval from small box (R13 X_t)
    t_int = Xsmall[1]
    F = json.load(open(os.path.join(HERE, 'kkt_field.json'), encoding='utf-8'))['x_polys']
    checked = {}
    ok_all = True
    for idx, name in enumerate(['xA', 's', 'm', 'n', 'lam']):
        pairs = F[name]
        coeffs = [Fr(int(a), int(b)) for a, b in pairs]
        val = CI.eval_poly_interval(coeffs, t_int)
        # corresponding large box interval: variable order xA,t,s,m,n,lam
        coord = [0, 2, 3, 4, 5][idx]
        lo, hi = Xlarge[coord].lo, Xlarge[coord].hi
        ok = (val.lo > lo) and (val.hi < hi)
        ok_all &= ok
        checked[name] = {
            'interval': [str(val.lo), str(val.hi)],
            'width_float': float(val.hi - val.lo),
            'inside_large_box': bool(ok),
        }
        print(name, 'width', float(val.hi - val.lo), 'inside_large', ok)
    # t coordinate itself is in Xsmall_t subset Xlarge_t
    t_ok = (t_int.lo > Xlarge[1].lo) and (t_int.hi < Xlarge[1].hi)
    ok_all &= t_ok
    checked['t'] = {'inside_large_box': bool(t_ok)}
    print('t inside_large', t_ok)
    assert ok_all

    out = {
        'small_radius': '1e-25', 'small_inside': True, 'small_K_max_width_float': float(maxw_small),
        'large_radius': '1e-3', 'large_inside': True, 'large_K_max_width_float': float(maxw_large),
        'coord_poly_degree_in_t': {name: max(i for i, (a, b) in enumerate(F[name]) if int(a) != 0)
                                   for name in ('xA', 's', 'm', 'n', 'lam')},
        'degree_over_Q_note': 'Pt irreducible of degree 43 (R10/R11); each stored polynomial is nonconstant of degree 42<43, hence each coordinate has degree 43',
        'coords': checked,
        'all_coords_in_K': bool(ok_all),
        'elapsed_s': round(time.time() - t0, 2),
    }
    json.dump(out, open(os.path.join(HERE, 'kkt_field_identify_cert.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print('WROTE kkt_field_identify_cert.json', out['elapsed_s'], 's')


if __name__ == '__main__':
    main()