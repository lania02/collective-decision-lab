import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Emit platform certificates: rational kappa points where orbit prior (h,1/3,1/3)
gives exact Ls=Lq=2k-3 (Fraction exact, static enumeration + seq backward induction).
Family: k = 3/2 + q/80, q=0..8, t=1/3.
"""
import os, json
from fractions import Fraction as F
BASE = _ROOT
sys_path = [os.path.join(BASE, "static"), os.path.join(BASE, "seq")]
import sys
for p in sys_path:
    sys.path.insert(0, p)
import certify_static as cs
import certify_seq as cseq

C = F(1, 5)
HERE = os.path.dirname(os.path.abspath(__file__))

CASES = [("3/2", "1/3"), ("121/80", "1/3"), ("61/40", "1/3"), ("123/80", "1/3"),
         ("31/20", "1/3"), ("25/16", "1/3"), ("63/40", "1/3"), ("127/80", "1/3"),
         ("8/5", "1/3")]

out = []
for ks, ts in CASES:
    k = F(ks); t = F(ts); h = k - 1
    worlds = [[h, t, t], [t, h, t], [t, t, h]]
    w = [F(1, 3)] * 3
    Ls, info = cs.lower_bound_exact(worlds, w)
    Lq, _, _ = cseq.backward_induction(worlds, w)
    plat = 2 * k - 3
    eq = (Ls / C == plat and Lq / C == plat)
    rec = dict(kappa=ks, t=ts, worlds=[[str(x) for x in r] for r in worlds],
               weights=["1/3"] * 3, Ls_acc=str(Ls), Lq_acc=str(Lq),
               plat_d=str(plat), Ls_c=float(Ls / C), Lq_c=float(Lq / C),
               exact_equality=bool(eq), design=list(map(str, info[0])),
               rule=list(map(str, info[1])))
    out.append(rec)
    print(f"k={ks} t={ts} Ls/c={float(Ls/C):.4f} Lq/c={float(Lq/C):.4f} "
          f"plat={float(plat):.4f} equality={eq} rule={info[1]}")
    assert eq, f"equality failed at {ks}"

json.dump(out, open(os.path.join(HERE, "platform_cert.json"), "w"), indent=1)
print("platform_cert.json written")
