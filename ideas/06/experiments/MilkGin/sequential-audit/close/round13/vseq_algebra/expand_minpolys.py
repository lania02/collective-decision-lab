"""Expand the six degree-43 minimal polynomials at kappa=2 as exact integer polynomials.

For a K-field coordinate y = P_y(t) with t a root of the irreducible Pt, the monic
minimal polynomial is
    M_y(Y) = Res_t(Pt(t), Y - P_y(t)) / lc(Pt)^deg(P_y).
The script computes the resultant with sympy, clears denominators to a primitive
integer polynomial, and verifies M_y(P_y(t)) == 0 in QQ[t]/(Pt) by exact Fraction
arithmetic. Each coordinate is computed in a separate process.
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from hashlib import sha256
from math import gcd, lcm
from pathlib import Path
import json
import time

HERE = Path(__file__).resolve().parent

NAMES = ("V", "xA", "s", "m", "n", "lam")


def _load_inputs() -> tuple[list[int], dict[str, list[list[int]]]]:
    fb = json.loads((HERE / "f_biv.json").read_text(encoding="utf-8"))
    Pt_desc = [int(c) for c in fb["Pt_desc"]]
    polys: dict[str, list[list[int]]] = {}
    polys["V"] = json.loads((HERE / "R_hensel.json").read_text(encoding="utf-8"))["R"]
    kkt = json.loads((HERE / "kkt_field.json").read_text(encoding="utf-8"))["x_polys"]
    for name in ("xA", "s", "m", "n", "lam"):
        polys[name] = kkt[name]
    return Pt_desc, polys


def _pairs_to_expr(pairs: list[list[int]], t):
    import sympy as sp

    expr = sp.Integer(0)
    for i, (n, d) in enumerate(pairs):
        if n:
            expr += sp.Rational(n, d) * t**i
    return expr


def _mulmod(a: list[Fraction], b: list[Fraction], monic_asc: list[Fraction]) -> list[Fraction]:
    deg = len(monic_asc) - 1
    out = [Fraction(0)] * (2 * deg - 1)
    for i, ai in enumerate(a):
        if not ai:
            continue
        for j, bj in enumerate(b):
            if bj:
                out[i + j] += ai * bj
    for k in range(len(out) - 1, deg - 1, -1):
        c = out[k]
        if not c:
            continue
        out[k] = Fraction(0)
        for j in range(deg):
            if monic_asc[j]:
                out[k - deg + j] -= c * monic_asc[j]
    return out[:deg]


def _verify_vanishes(ints_asc: list[int], p_pairs: list[list[int]], Pt_desc: list[int]) -> bool:
    deg = len(Pt_desc) - 1
    lc = Fraction(Pt_desc[0])
    monic_asc = [Fraction(c) / lc for c in reversed(Pt_desc)]
    p_asc = [Fraction(0)] * deg
    for i, (n, d) in enumerate(p_pairs):
        p_asc[i] = Fraction(n, d)
    acc = [Fraction(0)] * deg
    one = [Fraction(0)] * deg
    one[0] = Fraction(1)
    for c in reversed(ints_asc):
        acc = _mulmod(acc, p_asc, monic_asc)
        acc[0] += Fraction(c)
    return all(x == 0 for x in acc)


def _compute_one(args: tuple[str, list[int], list[list[int]]]) -> dict:
    name, Pt_desc, pairs = args
    import sympy as sp
    from sympy import primerange

    t0 = time.time()
    t, Y = sp.symbols("t Y")
    Pt_expr = sum(sp.Integer(c) * t ** i for i, c in enumerate(reversed(Pt_desc)))
    P_expr = _pairs_to_expr(pairs, t)
    Pt_poly = sp.Poly(Pt_expr, t, domain=sp.QQ)
    P_poly = sp.Poly(P_expr, t, domain=sp.QQ)
    deg_p = P_poly.degree()
    # resultant(Pt, Y - P) = lc(Pt)^deg(P) * prod_roots (Y - P(root))
    res_expr = sp.resultant(Pt_expr, Y - P_expr, t)
    res_poly = sp.Poly(res_expr, Y, domain=sp.QQ)
    if res_poly.degree() != 43:
        raise RuntimeError(f"{name}: resultant degree {res_poly.degree()} != 43")
    monic = res_poly * (sp.Rational(1, 1) / (Pt_poly.LC() ** deg_p))
    coeffs_desc = [sp.Rational(c) for c in monic.all_coeffs()]
    if coeffs_desc[0] != 1:
        raise RuntimeError(f"{name}: resultant normalization failed")
    den = 1
    for c in coeffs_desc:
        den = int(lcm(den, int(c.q)))
    ints_desc = [int(c * den) for c in coeffs_desc]
    g = 0
    for c in ints_desc:
        g = gcd(g, abs(c))
    ints_desc = [c // g for c in ints_desc]
    if ints_desc[0] < 0:
        ints_desc = [-c for c in ints_desc]
    ints_asc = list(reversed(ints_desc))
    vanish = _verify_vanishes(ints_asc, pairs, Pt_desc)

    mod_p = None
    for p in primerange(2, 2000):
        if ints_desc[0] % p == 0:
            continue
        try:
            if sp.Poly(ints_desc, Y, modulus=p).is_irreducible:
                mod_p = int(p)
                break
        except Exception:
            continue

    digits = [len(str(abs(c))) for c in ints_desc]
    poly_text = _format_poly(name, ints_desc)
    out = {
        "name": name,
        "degree": 43,
        "coordinate_polynomial_in_t": "P(t) mod Pt (degree <= 42, rational coefficients)",
        "deg_P": int(deg_p),
        "resultant_seconds": round(time.time() - t0, 3),
        "clearing_denominator_digits": len(str(den)),
        "gcd_removed_digits": len(str(g)),
        "primitive": True,
        "leading_coefficient": str(ints_desc[0]),
        "coefficient_count": len(ints_desc),
        "min_coefficient_digits": min(digits),
        "max_coefficient_digits": max(digits),
        "mod_p_irreducible": mod_p,
        "verify_m_of_P_mod_Pt_zero": bool(vanish),
        "polynomial_desc": [str(c) for c in ints_desc],
        "polynomial_txt": poly_text,
    }
    out["polynomial_sha256"] = sha256("\n".join(out["polynomial_desc"]).encode()).hexdigest()
    return out


def _format_poly(name: str, ints_desc: list[int]) -> str:
    lines = [f"Minimal polynomial m_{name}(Y), degree 43, primitive integer form:"]
    deg = len(ints_desc) - 1
    for idx, c in enumerate(ints_desc):
        e = deg - idx
        if e == 0:
            lines.append(f"{c}")
        else:
            lines.append(f"{c}*Y^{e}")
    return "\n".join(lines) + "\n"


def main() -> int:
    Pt_desc, polys = _load_inputs()
    jobs = [(name, Pt_desc, polys[name]) for name in NAMES]
    results: dict[str, dict] = {}
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=len(jobs)) as ex:
        futs = {ex.submit(_compute_one, job): job[0] for job in jobs}
        for fut in as_completed(futs):
            name = futs[fut]
            res = fut.result()
            results[name] = res
            print(
                f"{name}: degree=43 digits={res['min_coefficient_digits']}..{res['max_coefficient_digits']} "
                f"mod_p={res['mod_p_irreducible']} vanish={res['verify_m_of_P_mod_Pt_zero']} "
                f"t={res['resultant_seconds']}s",
                flush=True,
            )
            (HERE / f"minpoly_{name}.json").write_text(
                json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8"
            )
            (HERE / f"minpoly_{name}.txt").write_text(res["polynomial_txt"], encoding="utf-8")
    summary = {
        "degree": 43,
        "coordinates": list(NAMES),
        "elapsed_s": round(time.time() - t0, 2),
        "all_verify_m_of_P_mod_Pt_zero": all(r["verify_m_of_P_mod_Pt_zero"] for r in results.values()),
        "all_degree_43": all(r["degree"] == 43 for r in results.values()),
        "all_primitive": all(r["primitive"] for r in results.values()),
        "all_mod_p_irreducible": all(r["mod_p_irreducible"] is not None for r in results.values()),
        "by_name": {
            n: {
                "mod_p_irreducible": results[n]["mod_p_irreducible"],
                "coefficient_digits": [results[n]["min_coefficient_digits"], results[n]["max_coefficient_digits"]],
                "polynomial_sha256": results[n]["polynomial_sha256"],
                "resultant_seconds": results[n]["resultant_seconds"],
            }
            for n in NAMES
        },
    }
    (HERE / "minpoly_all_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1), encoding="utf-8"
    )
    print(json.dumps(summary, ensure_ascii=False, indent=1))
    return 0 if summary["all_verify_m_of_P_mod_Pt_zero"] and summary["all_mod_p_irreducible"] else 1


if __name__ == "__main__":
    raise SystemExit(main())