from fractions import Fraction as F
import r12_common as C
P0=C.polys_f(F(1,3),F(0)); P1=C.polys_f(F(1,3)-F(1,1000),F(1,1000))
for ch in P0:
    diff={k: (P1[ch].get(k,F(0))-P0[ch].get(k,F(0)))*1000 for k in set(P0[ch])|set(P1[ch])}
    diff={k:v for k,v in diff.items() if v}
    print('CH',ch,'nterms',len(P0[ch]),'diff terms',len(diff))
    for k,v in sorted(diff.items()): print('  ',k,v)
