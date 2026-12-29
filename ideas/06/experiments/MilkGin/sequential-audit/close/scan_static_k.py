import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # experiment root of this file
import sys, time
sys.path.insert(0, _os.path.join(_ROOT, "close"))
import scan_kappa as sk
for k in [1.50,1.52,1.54,1.56,1.58,1.60,1.62,1.64,1.66,1.68,1.70,1.75,1.80,2.0]:
    t0=time.time(); t,s,x = sk.solve_static(k)
    print(f"kappa={k:.2f} Fs={s/0.2:.8f} Fs-(2k-3)={s/0.2-(2*k-3):+.3e}  x={x.round(4).tolist()} ({time.time()-t0:.1f}s)", flush=True)
