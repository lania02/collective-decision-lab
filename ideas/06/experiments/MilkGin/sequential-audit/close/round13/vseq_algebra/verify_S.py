# -*- coding: utf-8 -*-
"""R14 验证：R1p(t,S(t))≡0 mod Pt（QQ 精确），并输出 S(t*) 数值与 s* 比较。"""
import os, json, time
import sympy as sp
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
R7 = os.path.normpath(os.path.join(HERE, r'..\..\round7\vseq_algebra'))
t, s = sp.symbols('t s')
D = json.load(open(os.path.join(HERE, 'f_biv.json'), encoding='utf-8'))
Pt = sp.Poly.from_list([int(c) for c in D['Pt_desc']], t, domain=sp.QQ)
R1j = json.load(open(os.path.join(HERE, 'R1p.json'), encoding='utf-8'))
deg_t, deg_s = R1j['deg_t'], R1j['deg_s']
coeffs = [[sp.Rational(0)] * (deg_t + 1) for _ in range(deg_s + 1)]
for key, v in R1j['coeffs'].items():
    i, j = map(int, key.split(','))
    coeffs[j][i] = sp.Rational(v)
Sj = json.load(open(os.path.join(HERE, 'S_hensel.json'), encoding='utf-8'))['S']
S = [sp.Rational(a, b) for a, b in Sj]
Sp = sp.Poly(sum(S[i] * t**i for i in range(len(S))), t, domain=sp.QQ)

t0 = time.time()
res = sp.Poly(0, t, domain=sp.QQ)
Fs = [sp.Poly.from_list(list(reversed(coeffs[j])), t, domain=sp.QQ) for j in range(deg_s + 1)]
for j in range(deg_s, -1, -1):
    res = res * Sp + Fs[j]
    res = res.rem(Pt)
    print(f'[{time.time()-t0:5.1f}s] after s^{j}: zero={res.is_zero}', flush=True)
print('R1p(t,S(t)) mod Pt zero:', res.is_zero, 'time', round(time.time()-t0, 2))

# numeric S(t*) vs s*
mp.mp.dps = 180
Pt_desc = [int(c) for c in D['Pt_desc']]
def peval(co, x):
    r = mp.mpf(0)
    for c in co:
        r = r * x + c
    return r
def pder(co, x):
    r = mp.mpf(0); n = len(co) - 1
    for i, c in enumerate(co[:-1]):
        r = r * x + (n - i) * mp.mpf(c)
    return r
tr = mp.mpf('0.29283146582607599337251205789')
for _ in range(15):
    tr = tr - peval(Pt_desc, tr) / pder(Pt_desc, tr)
val = mp.mpf(0)
for i in range(len(S) - 1, -1, -1):
    val = val * tr + mp.mpf(int(S[i].p)) / mp.mpf(int(S[i].q))
print('S(t*)', mp.nstr(val, 80))
print('s* HP', '0.869317680158503693373797002923')
print('diff vs 30-digit s*', mp.nstr(val - mp.mpf('0.869317680158503693373797002923'), 20))

out = {'is_zero': bool(res.is_zero), 'elapsed_s': round(time.time() - t0, 2),
       'S_at_tstar': mp.nstr(val, 80)}
json.dump(out, open(os.path.join(HERE, 'verify_S.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
print('WROTE verify_S.json')