"""Independently verify the six expanded degree-43 minimal polynomials.

Checks for each coordinate y = P_y(t):
  1. degree 43, positive leading coefficient, primitive integer coefficients;
  2. exact vanishing m_y(P_y(t)) == 0 in QQ[t]/(Pt) using Fraction arithmetic;
  3. degree 43 and irreducibility of m_y mod 163 (Gauss lemma witness).

This script re-reads only the saved JSON certificates and does not recompute
the expensive resultants.
"""

from __future__ import annotations

from fractions import Fraction
from math import gcd
from pathlib import Path
import json
import time

import sympy as sp

HERE = Path(__file__).resolve().parent
NAMES = ("V", "xA", "s", "m", "n", "lam")
P_MOD = 163


def mulmod(a, b, monic_asc):
    d = len(monic_asc) - 1
    out = [Fraction(0)] * (2 * d - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] += ai * bj
    for k in range(len(out) - 1, d - 1, -1):
        c = out[k]
        if c:
            out[k] = Fraction(0)
            for j in range(d):
                if monic_asc[j]:
                    out[k - d + j] -= c * monic_asc[j]
    return out[:d]


def vanishes(ints_desc, pairs, Pt_desc):
    d = len(Pt_desc) - 1
    lc = Fraction(Pt_desc[0])
    monic_asc = [Fraction(c) / lc for c in reversed(Pt_desc)]
    p_asc = [Fraction(0)] * d
    for i, (n, den) in enumerate(pairs):
        p_asc[i] = Fraction(n, den)
    acc = [Fraction(0)] * d
    for c in reversed(ints_desc):
        acc = mulmod(acc, p_asc, monic_asc)
        acc[0] += c
    return all(x == 0 for x in acc)


def main():
    t0 = time.time()
    fb = json.loads((HERE / "f_biv.json").read_text(encoding="utf-8"))
    Pt_desc = [int(c) for c in fb["Pt_desc"]]
    polys = {"V": json.loads((HERE / "R_hensel.json").read_text(encoding="utf-8"))["R"]}
    kkt = json.loads((HERE / "kkt_field.json").read_text(encoding="utf-8"))["x_polys"]
    for n in ("xA", "s", "m", "n", "lam"):
        polys[n] = kkt[n]

    y = sp.Symbol("Y")
    rows = {}
    all_ok = True
    for name in NAMES:
        data = json.loads((HERE / f"minpoly_{name}.json").read_text(encoding="utf-8"))
        coeffs = [int(c) for c in data["polynomial_desc"]]
        deg_ok = len(coeffs) == 44 and coeffs[0] > 0
        g = 0
        for c in coeffs:
            g = gcd(g, abs(c))
        primitive = deg_ok and g == 1
        vanish = deg_ok and vanishes(list(reversed(coeffs)), polys[name], Pt_desc)
        lead_mod = coeffs[0] % P_MOD if deg_ok else 0
        poly_mod = sp.Poly(coeffs, y, modulus=P_MOD) if lead_mod else None
        mod_deg_ok = poly_mod is not None and poly_mod.degree() == 43
        mod_irred = bool(poly_mod.is_irreducible) if mod_deg_ok else False
        ok = bool(deg_ok and primitive and vanish and mod_deg_ok and mod_irred)
        all_ok &= ok
        rows[name] = {
            "degree_43_positive_leading": deg_ok,
            "primitive": primitive,
            "vanishes_mod_Pt": bool(vanish),
            "mod_163_degree_43": bool(mod_deg_ok),
            "mod_163_irreducible": mod_irred,
            "pass": ok,
        }
        print(f"{name}: pass={ok} vanish={vanish} mod163_irred={mod_irred}")
    out = {
        "all_pass": bool(all_ok),
        "mod_p": P_MOD,
        "coordinates": list(NAMES),
        "rows": rows,
        "elapsed_s": round(time.time() - t0, 3),
    }
    (HERE / "minpoly_verify.json").write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"verify_minpolys: {'ALL PASS' if all_ok else 'FAIL'} ({out['elapsed_s']}s)")
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())