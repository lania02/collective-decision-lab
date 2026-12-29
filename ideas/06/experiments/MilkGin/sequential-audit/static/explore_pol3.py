"""Fine search (vectorized): alpha, beta; locate worst worlds."""
import numpy as np
C=0.2
def accs_arr(R):
    r1,r2,r3=R[:,0],R[:,1],R[:,2]
    return np.stack([1-C*(r1+r2+r3),1-C+C*(r1-r2-r3),1-C+C*(r2-r1-r3),1-C+C*(r3-r1-r2)],axis=1)
def feasible_arr(R):
    r1,r2,r3=R[:,0],R[:,1],R[:,2]
    ok=(R>=0).all(1)&(R<=1).all(1)
    a1=1-C+C*(r1-r2-r3);a2=1-C+C*(r2-r1-r3);a3=1-C+C*(r3-r1-r2)
    return ok&(np.minimum(np.minimum(a1,a2),a3)>=3/5-1e-12)

# build point set
pts=[]
for i in range(41):
    for j in range(41):
        for k in range(41):
            pts.append((i/40,j/40,k/40))
rng=np.random.default_rng(11)
pts+=list(rng.random((300000,3)))
P=np.array(pts); P=P[feasible_arr(P)]
A=accs_arr(P); REG=A.max(1,keepdims=True)-A
N=len(P); print("N=",N)

# outcome probs per cross design: design (i,j)
def outP_arr(R,i,j):
    ri,rj=R[:,i],R[:,j]
    return np.stack([(1-ri)*(1-rj),(1-ri)*rj,ri*(1-rj),ri*rj],axis=1)
designs=[(0,1,2),(0,2,1),(1,2,0)]
PD={}
for i,j,k in designs:
    PD[(i,j)]=outP_arr(P,i,j)

def policy_value(alpha,beta):
    E=np.zeros(N)
    for i,j,k in designs:
        Pd=PD[(i,j)]
        # 00: MAJ alpha, Jk 1-a; 01 Jj; 10 Ji; 11 Ji beta, Jj 1-b
        ev=(Pd[:,0]*(alpha*REG[:,0]+(1-alpha)*REG[:,k+1])
            +Pd[:,1]*REG[:,j+1]+Pd[:,2]*REG[:,i+1]
            +Pd[:,3]*(beta*REG[:,i+1]+(1-beta)*REG[:,j+1]))
        E+=ev/3
    return E

res=[]
for alpha in np.arange(0.48,0.571,0.01):
    for beta in [0.4,0.45,0.5,0.55,0.6]:
        E=policy_value(alpha,beta)
        res.append((E.max(),alpha,beta))
res.sort()
for v,a,b in res[:10]:
    print(f"alpha={a:.2f} beta={b:.2f} max={v:.5f}")

v,a,b=res[0]; E=policy_value(a,b)
idx=np.argmax(E); r=P[idx]
print("\nworst r=",np.round(r,4),"E=",E[idx])
print("accs",np.round(A[idx],3),"reg",np.round(REG[idx],3))
