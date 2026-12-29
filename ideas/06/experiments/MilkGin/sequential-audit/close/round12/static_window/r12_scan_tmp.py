from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize_scalar
import r12_common as C
def poly_float(poly):
    return lambda x: sum(float(v)*x[0]**e[0]*x[1]**e[1]*x[2]**e[2] for e,v in poly.items())
for hstr in ['6667/10000','6668/10000','66685/100000','6669/10000','6670/10000']:
    h=F(hstr); psi=float(C.psi_of(h))
    print('h',hstr,'psi',psi)
    for wp in [F(0),F(1,1000000),F(1,100000),F(1,10000),F(1,297),F(1,255),F(67,28641)]:
        wd=F(1,3)-wp; P=C.polys_f(wd,wp); f=poly_float(P['J0'])
        res=minimize_scalar(lambda t: -f((float(h),t,t)), bounds=(0.0,float(h)), method='bounded', options={'xatol':1e-15})
        t=res.x; val=-res.fun
        print(' wp',float(wp),'t*',round(t,12),'diff',val-psi,'t-1/3',t-1/3)
