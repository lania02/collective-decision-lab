from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize_scalar
import r12_common as C
def poly_float(poly):
    return lambda x: sum(float(v)*x[0]**e[0]*x[1]**e[1]*x[2]**e[2] for e,v in poly.items())
for hs in ['66680/100000','66682/100000','66684/100000','66685/100000']:
    h=F(hs); psi=float(C.psi_of(h)); best=(-1e9,None,None)
    for k in range(4,31,2):
        wp=F(k,10000); P=C.polys_f(F(1,3)-wp,wp)
        vals=[]
        for ch in ['J0','J1','J2']:
            f=poly_float(P[ch]); rr=minimize_scalar(lambda t: -f((float(h),t,t)), bounds=(0.0,float(h)), method='bounded', options={'xatol':1e-14}); vals.append(-rr.fun)
        diff=max(vals)-psi
        if diff<0 and -diff>best[0]: best=(-diff,k/10000)
    print(hs,'best diff',best,'margin',-best[0])
