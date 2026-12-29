import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # experiment root of this file
import numpy as np
z = np.load(_os.path.join(_ROOT, "seq", "cutplane_z.npy"))
N1, N2 = 3, 18
Z3 = z[1+N1+N2:1+N1+N2+144].reshape(3,2,3,2,4)
np.set_printoptions(precision=4, suppress=True)
for x1 in range(2):
    for c2 in range(3):
        for x2 in range(2):
            print("x1",x1,"c2",c2,"x2",x2, Z3[0,x1,c2,x2])
print("z1", z[1:4])
print("z2", z[4:22].reshape(3,2,3))
print("V", z[-1])
