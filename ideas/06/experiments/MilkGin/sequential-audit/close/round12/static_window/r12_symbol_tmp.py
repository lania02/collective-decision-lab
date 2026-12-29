import sympy as sp
from fractions import Fraction as F
import r12_common as C
P0=C.polys_f(F(1,3),F(0)); P1=C.polys_f(F(1,3)-F(1,1000),F(1,1000))
r=sp.symbols('r0 r1 r2'); h=sp.symbols('h', positive=True)
Delta=0
keys=set(P0['J0'])|set(P1['J0'])
for k in keys:
    d=(P1['J0'].get(k,F(0))-P0['J0'].get(k,F(0)))*1000
    if d: Delta += sp.Rational(d.numerator,d.denominator)*r[0]**k[0]*r[1]**k[1]*r[2]**k[2]
Delta=sp.expand(Delta)
print('Delta=',sp.factor(Delta))
subs={r[0]:h, r[1]:sp.Rational(1,3)+sp.symbols('v'), r[2]:sp.Rational(1,3)-sp.symbols('v')}
print('Delta(h,1/3+v,1/3-v)=',sp.factor(sp.expand(Delta.subs(subs))))
# full expansion with r0=h-u, r1=1/3+v+w, r2=1/3-v+w
u,v,w=sp.symbols('u v w')
subs2={r[0]:h-u, r[1]:sp.Rational(1,3)+v+w, r[2]:sp.Rational(1,3)-v+w}
print('Delta around=',sp.expand(Delta.subs(subs2)))
fD=sp.expand(sum(sp.Rational(vv.numerator,vv.denominator)*r[0]**k[0]*r[1]**k[1]*r[2]**k[2] for k,vv in P0['J0'].items()))
psi=2*h-1+h**2*(1-2*h)/3+sp.Rational(2,81)
gap=sp.expand(psi-fD.subs(subs2))
print('gap around=',gap)
