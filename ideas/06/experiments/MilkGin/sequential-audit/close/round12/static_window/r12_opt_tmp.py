from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize
import r12_common as C
h=0.6667; kappa=1+h; psi=float(C.psi_of(F(6667,10000)))
P=C.polys_f(F(98,297),F(1,297))
def fval(x, poly):
    return sum(float(v)*x[0]**e[0]*x[1]**e[1]*x[2]**e[2] for e,v in poly.items())
for ch in ['MAJ','J0','J1','J2']:
    poly=P[ch]
    cons=[{'type':'ineq','fun':lambda x,i=i: h-(x[(i+1)%3]+x[(i+2)%3]-x[i])} for i in range(3)]
    best=(-1,None)
    for st in [(1/3,1/3,h),(1/3,h,1/3),(h,1/3,1/3),(0.3375,0.3375,h),(h,h,h),(0.5,0.5,0.5),(0.6,0.1,0.1),(0.4,0.4,0.4),(0.1,0.1,0.1)]:
        r=minimize(lambda x:-fval(x,poly), st, bounds=[(0,1)]*3, constraints=cons, method='SLSQP', options={'ftol':1e-16,'maxiter':1000})
        if r.success and -r.fun>best[0]: best=(-r.fun,r.x)
    print(ch, 'best', best[0], 'diffpsi', best[0]-psi, 'x', best[1])
