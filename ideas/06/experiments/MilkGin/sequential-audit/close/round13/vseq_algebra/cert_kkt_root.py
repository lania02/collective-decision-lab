# -*- coding: utf-8 -*-
"""R13: exact rational Krawczyk certificate for the R7 6-variable KKT root.

Uses interval arithmetic with Fractions only; no floating point is used in the
certificate.  x0 is the 30-digit KKT point recorded in R10; Y is an approximate
inverse Jacobian rounded to denominator 10^15.  If K(X) lies strictly inside X,
the KKT system has exactly one solution in X.
"""
import os, sys, json, time
from fractions import Fraction as Fr
import sympy as sp
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
R7 = os.path.normpath(os.path.join(HERE, r'..\..\round7\vseq_algebra'))
R10 = os.path.normpath(os.path.join(HERE, r'..\..\round10\vseq_algebra'))
sys.path.insert(0, R7)
import kkt_system as K


class Iv:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        self.lo = Fr(lo)
        self.hi = Fr(hi)

    def __add__(self, o):
        o = o if isinstance(o, Iv) else Iv(o)
        return Iv(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o):
        o = o if isinstance(o, Iv) else Iv(o)
        return Iv(self.lo - o.hi, self.hi - o.lo)

    def __mul__(self, o):
        o = o if isinstance(o, Iv) else Iv(o)
        a, b, c, d = self.lo, self.hi, o.lo, o.hi
        vals = (a*c, a*d, b*c, b*d)
        return Iv(min(vals), max(vals))

    __rmul__ = __mul__
    __radd__ = __add__

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def pow(self, n):
        r = Iv(1)
        for _ in range(n):
            r = r * self
        return r

    def __repr__(self):
        return f'Iv({float(self.lo):.6g},{float(self.hi):.6g})'


def poly_terms(expr, syms):
    p = sp.Poly(sp.expand(expr), *syms, domain=sp.QQ)
    return [(sp.Rational(c), exps) for exps, c in p.terms()]


def eval_terms(terms, env):
    s = Iv(0)
    for c, exps in terms:
        t = Iv(Fr(int(c.p), int(c.q)))
        for v, e in zip(env, exps):
            if e:
                t = t * v.pow(e)
        s = s + t
    return s


def interval_apply_const(M, V):
    """M: constant 6x6 Fr matrix, V: list of Iv -> list Iv."""
    out = []
    for i in range(len(M)):
        row = Iv(0)
        for j in range(len(M[i])):
            if M[i][j]:
                row = row + V[j] * M[i][j]
        out.append(row)
    return out


def interval_matmul(A, B):
    """A interval 6x6, B interval 6x6 -> interval 6x6."""
    n = len(A); m = len(B[0]); k = len(B)
    out = [[Iv(0) for _ in range(m)] for _ in range(n)]
    for i in range(n):
        for j in range(m):
            s = Iv(0)
            for q in range(k):
                s = s + A[i][q] * B[q][j]
            out[i][j] = s
    return out


def main():
    t0 = time.time()
    jr = json.load(open(os.path.join(R10, 'vseq_r10.json'), encoding='utf-8'))
    hp = jr['kkt_hp']
    names = [str(q) for q in K.SYMS]
    x0 = [Fr(hp[name]) for name in names]
    print('x0', x0)

    syms = K.SYMS
    E = list(K.EQ)
    J = [[sp.diff(E[i], syms[j]) for j in range(6)] for i in range(6)]
    Et = [poly_terms(e, syms) for e in E]
    Jt = [[poly_terms(J[i][j], syms) for j in range(6)] for i in range(6)]

    # approximate inverse at x0, rounded to denominator 10^15
    mp.mp.dps = 60
    Jn = mp.matrix(6, 6)
    env0 = [Iv(x) for x in x0]
    for i in range(6):
        for j in range(6):
            v = eval_terms(Jt[i][j], env0)
            Jn[i, j] = mp.mpf(int(v.lo.numerator)) / mp.mpf(int(v.lo.denominator))
    Yn = Jn ** -1
    D = 10 ** 15
    Y = [[Fr(int(mp.nint(Yn[i, j] * D)), D) for j in range(6)] for i in range(6)]
    print('Y ready', round(time.time() - t0, 2))

    for rad_str in ('1e-25', '1e-26', '1e-27', '1e-28', '1e-29'):
        num, den = rad_str.split('e-')
        rad = Fr(int(num), 10 ** int(den))
        X = [Iv(x - rad, x + rad) for x in x0]
        delta = [Iv(-rad, rad) for _ in range(6)]
        Fx0 = [eval_terms(Et[i], env0) for i in range(6)]
        JX = [[eval_terms(Jt[i][j], X) for j in range(6)] for i in range(6)]
        # A = I - Y*JX
        YJ = [[Iv(0) for _ in range(6)] for _ in range(6)]
        for i in range(6):
            for j in range(6):
                s = Iv(0)
                for k in range(6):
                    if Y[i][k]:
                        s = s + JX[k][j] * Y[i][k]
                YJ[i][j] = s
        A = [[Iv(Fr(1) if i == j else Fr(0)) - YJ[i][j] for j in range(6)] for i in range(6)]
        Ad = interval_apply_const(Y, Fx0)
        A_delta = interval_apply_const([[A[i][j].lo for j in range(6)] for i in range(6)], delta) if False else None
        # multiply interval A by interval delta
        Ad2 = []
        for i in range(6):
            s = Iv(0)
            for j in range(6):
                s = s + A[i][j] * delta[j]
            Ad2.append(s)
        Kint = []
        for i in range(6):
            Kint.append(Iv(x0[i]) - Ad[i] + Ad2[i])
        inside = all(Kint[i].lo > X[i].lo and Kint[i].hi < X[i].hi for i in range(6))
        widths = [float(Kint[i].hi - Kint[i].lo) for i in range(6)]
        print('rad', rad_str, 'inside', inside, 'max K width', max(widths))
        if inside:
            out = {
                'variables': names,
                'x0': [str(x) for x in x0],
                'radius': rad_str,
                'inside': True,
                'K_centers': [str((Kint[i].lo + Kint[i].hi) / 2) for i in range(6)],
                'K_widths': [str(Kint[i].hi - Kint[i].lo) for i in range(6)],
                'Y_denom': D,
                'elapsed_s': round(time.time() - t0, 2),
            }
            json.dump(out, open(os.path.join(HERE, 'kkt_root_cert.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
            print('WROTE kkt_root_cert.json; elapsed', out['elapsed_s'])
            break
    else:
        print('FAILED')


if __name__ == '__main__':
    main()