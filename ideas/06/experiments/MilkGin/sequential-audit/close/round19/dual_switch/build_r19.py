# -*- coding: utf-8 -*-
"""R19 构建脚本：生成 r19_certificate.json。

数值定位（scipy）只用于给出 Krawczyk 中心点候选；写入 JSON 后，
verify_r19.py 只使用 JSON 中的精确 Fraction 盒与 sympy 精确代数重算。
"""
from __future__ import annotations

import json
import os
import sys
import time
from fractions import Fraction as F

import sympy as sp
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import r19_core as c  # noqa: E402
import policy_E as pe  # noqa: E402


def fs(x):
    return str(F(x))


def solve_numeric(name, hf, guess):
    vs, Fs = c.system(name)
    syms = (c.h,) + tuple(vs)
    fns = [sp.lambdify(syms, f, "numpy") for f in Fs]
    dim = len(vs)
    lo = [0.0] * dim
    hi = [float(hf)] * 2 + [1.0] * (dim - 2) if dim > 2 else [float(hf), float(hf), 1.0]
    if name == "I_div":
        lo[2] = -0.1  # 中心点 q>0，但允许迭代试探
    if name == "mixed3":
        hi = [float(hf), min(float(hf), 0.5), 1.0]

    def resid(z):
        return [float(fn(hf, *z)) for fn in fns]

    starts = [list(guess)]
    if name == "mixed3":
        starts += [[0.30, 0.063, 0.06], [0.28, 0.066, 0.072]]
    elif name == "I_div":
        starts += [[0.2629, 0.09636, 1.0e-5, 0.3089]]
    elif name == "I":
        starts += [[0.32, 0.063, 0.05, 0.38]]
    elif name == "II":
        starts += [[0.283, 0.066, 0.0726, 0.4057]]
    best = None
    for s in starts:
        r = least_squares(resid, s, bounds=(lo, hi), xtol=1e-15, ftol=1e-15,
                          gtol=1e-15, max_nfev=2000)
        if best is None or r.cost < best.cost:
            best = r
    if best.cost > 1e-25:
        raise RuntimeError(f"numeric root failed {name} h={hf} cost={best.cost}")
    x0 = [F(float(v)).limit_denominator(10 ** 7) for v in best.x]
    return x0, best.x, float(best.cost)


def build_fixed(name, hl, hu, radius, guess, endpoints=True):
    h0 = (hl + hu) / 2
    x0, xfl, cost = solve_numeric(name, float(h0), guess)
    r = c.param_krawczyk(name, hl, hu, h0, x0, radius, endpoints=endpoints)
    if not r["inclusion"]:
        raise RuntimeError(f"fixed box failed {name} {hl}-{hu}: {r['in_box']} contr={r['contraction_float']}")
    if endpoints and not all(all(v) for v in r["end_in"].values()):
        raise RuntimeError(f"endpoint inclusion failed {name}")
    j = c.krawczyk_json(r)
    j["numeric_cost"] = cost
    return j, r, x0


def build_mixed_switch(hl, hu, radius, label):
    j, r, x0 = build_fixed("mixed3", hl, hu, radius, [0.3, 0.063, 0.06], endpoints=True)
    vs = [c.t, c.q0, c.q]
    out = {"krawczyk": j, "end_beta": {}, "end_alpha_plus_beta": {}, "end_den": {}}
    for tag, hv in (("lo", hl), ("hi", hu)):
        al, be, den = c.alpha_beta_box(vs, hv, x0, c.IV(hv, hv), r["endK"][tag])
        if be is None:
            raise RuntimeError(f"switch {label} endpoint {tag}: den straddle {den}")
        out["end_beta"][tag] = c.iv_json(be)
        out["end_alpha_plus_beta"][tag] = c.iv_json(al + be)
        out["end_den"][tag] = c.iv_json(den)
        j["x0"] = [fs(v) for v in r["x0"]]
    al, be, den = c.alpha_beta_box(vs, (hl + hu) / 2, x0, c.IV(hl, hu), r["K"])
    out["box_beta"] = None if be is None else c.iv_json(be)
    out["box_alpha_plus_beta"] = None if be is None else c.iv_json(al + be)
    out["box_den"] = c.iv_json(den)
    return out, r, x0


def build_core():
    start, end = F(7589, 10000), F(7961, 10000)
    N0 = 26
    width = (end - start) / N0
    leaves = []
    splits = [0]
    t_start = time.time()

    def rec(a, b, guess):
        h0 = (a + b) / 2
        dh = (b - a) / 2
        rad = [2 * dh, F(2, 3) * dh, dh]
        try:
            x0, xfl, cost = solve_numeric("mixed3", float(h0), guess)
        except Exception as e:
            if b - a < F(1, 200000):
                raise
            splits[0] += 1
            mid = (a + b) / 2
            rec(a, mid, guess)
            rec(mid, b, guess)
            return
        r = c.param_krawczyk("mixed3", a, b, h0, x0, rad, endpoints=False)
        ok = r["inclusion"]
        al = be = den = None
        if ok:
            al, be, den = c.alpha_beta_box([c.t, c.q0, c.q], h0, x0, c.IV(a, b), r["K"])
            ok = (be is not None and be.lo > 0 and be.hi < 1
                  and (al + be).lo > 0 and (al + be).hi < 1)
        if ok:
            j = c.krawczyk_json(r)
            j["numeric_cost"] = cost
            j["alpha"] = c.iv_json(al)
            j["beta"] = c.iv_json(be)
            j["alpha_plus_beta"] = c.iv_json(al + be)
            j["den"] = c.iv_json(den)
            leaves.append(j)
            return
        if b - a < F(1, 200000):
            raise RuntimeError(f"core leaf still failing [{a},{b}] inclusion={r['inclusion']} contr={r['contraction_float']}")
        splits[0] += 1
        mid = (a + b) / 2
        rec(a, mid, guess)
        rec(mid, b, [float(v) for v in x0])

    for i in range(N0):
        a = start + width * i
        b = start + width * (i + 1)
        rec(a, b, [0.3, 0.063, 0.06])
    leaves.sort(key=lambda j: F(j["hl"]))
    # 覆盖检查
    assert F(leaves[0]["hl"]) == start and F(leaves[-1]["hu"]) == end
    for i in range(len(leaves) - 1):
        assert F(leaves[i]["hu"]) == F(leaves[i + 1]["hl"])
    return dict(interval=[fs(start), fs(end)], n_initial=N0,
                n_leaves=len(leaves), n_splits=splits[0],
                secs=time.time() - t_start, leaves=leaves)


def build_symbolic():
    items = list(pe.all_E())
    groups = {}
    for d, r, e in items:
        key = sp.expand(e)
        groups.setdefault(key, dict(count=0, reps=[]))
        groups[key]["count"] += 1
        groups[key]["reps"].append([list(d), list(r)])
    active_keys = [("P0", ((0, 1), (0, 2, 1, 0))),
                   ("P1", ((0, 1), (3, 2, 1, 0))),
                   ("P2", ((0, 1), (3, 2, 1, 1))),
                   ("P3", ((0, 1), (0, 2, 1, 1)))]
    E = {(tuple(d), tuple(r)): sp.expand(e) for d, r, e in items}
    P = {nm: E[key] for nm, key in active_keys}
    active_out = []
    seen = set()
    for nm, key in active_keys:
        e = P[nm]
        if e in seen:
            raise RuntimeError(f"active class duplicate {nm}")
        seen.add(e)
        g = groups[e]
        active_out.append(dict(name=nm, rep=[list(key[0]), list(key[1])],
                               count=g["count"], members=g["reps"]))
    nonactive = [(e, g) for e, g in groups.items() if e not in seen]
    # 差多项式去重（相对 P0）
    diffs = {}
    for e, g in nonactive:
        de = sp.expand(e - P["P0"])
        diffs.setdefault(de, dict(count=0, reps=[]))
        diffs[de]["count"] += g["count"]
        diffs[de]["reps"].extend(g["reps"])
    # 每个非活动类选一个代表策略；差多项式按其类分组
    diff_list = []
    for de, dg in diffs.items():
        diff_list.append(de)
    diff_keys = sorted(diffs.keys(), key=lambda z: str(z))
    diff_out = []
    for de in diff_keys:
        dg = diffs[de]
        rep = dg["reps"][0]
        diff_out.append(dict(count=dg["count"], rep=rep))
    diffs_sorted = {de: diffs[de] for de in diff_keys}
    return dict(
        n_policies=len(items), n_classes=len(groups),
        active_classes=active_out, n_active_policies=sum(a["count"] for a in active_out),
        n_nonactive_policies=sum(g["count"] for e, g in nonactive),
        n_nonactive_classes=len(nonactive), n_diff_classes=len(diffs),
        identity_P0_plus_P2_eq_P1_plus_P3=bool(sp.expand(P["P0"] + P["P2"] - P["P1"] - P["P3"]) == 0),
        X_eq_P1_minus_P0=bool(sp.expand(P["P1"] - P["P0"] - c.X) == 0),
        Y_eq_P2_minus_P0=bool(sp.expand(P["P2"] - P["P0"] - c.Y) == 0),
        P3_eq_P0_plus_Y_minus_X=bool(sp.expand(P["P3"] - (P["P0"] + c.Y - c.X)) == 0),
        diff_classes=diff_out,
    ), E, P, diffs_sorted


def build_nonactive(diffs, global_box, P):
    h_iv, t_iv, q0_iv, q_iv = (global_box[k] for k in ("h", "t", "q0", "q"))
    box = {c.h: h_iv, c.t: t_iv, c.q0: q0_iv, c.q: q_iv}
    point = [iv.mid() for iv in (h_iv, t_iv, q0_iv, q_iv)]
    p_sym = {c.h: c.sym_rat(point[0]), c.t: c.sym_rat(point[1]),
             c.q0: c.sym_rat(point[2]), c.q: c.sym_rat(point[3])}
    p_f = {c.h: point[0], c.t: point[1], c.q0: point[2], c.q: point[3]}
    classes = []
    min_lo = None
    tight = None
    t0 = time.time()
    P0, P2 = P["P0"], P["P2"]
    for idx, de in enumerate(diffs):
        e = de + P0  # 该类任一策略的 E 多项式
        v0 = c.centered_form(sp.expand(e - P0), p_sym, p_f, box)
        v2 = c.centered_form(sp.expand(e - P2), p_sym, p_f, box)
        if v0.lo > 0 and (v2.lo <= 0 or v0.lo >= v2.lo):
            ref, chosen = "P0", v0
        elif v2.lo > 0:
            ref, chosen = "P2", v2
        else:
            ref, chosen = None, None
        classes.append(dict(reference=ref, p0=c.iv_json(v0), p2=c.iv_json(v2),
                            chosen=c.iv_json(chosen) if chosen is not None else None))
        if chosen is not None and (min_lo is None or chosen.lo < min_lo):
            min_lo = chosen.lo
            tight = idx
    return dict(all_positive=bool(min_lo is not None and min_lo > 0),
                min_lower=fs(min_lo) if min_lo is not None else None,
                tight_index=tight, secs=time.time() - t0,
                classes=classes)


def main():
    print("symbolic groups...")
    sym, E, P, diffs = build_symbolic()
    print("policies", sym["n_policies"], "classes", sym["n_classes"],
          "active", sym["n_active_policies"], "nonactive", sym["n_nonactive_policies"],
          "diff classes", sym["n_diff_classes"])

    entry_hl, entry_hu = F(6957, 10000), F(6958, 10000)
    print("entry...")
    entry_j, entry_r, entry_x0 = build_fixed(
        "I_div", entry_hl, entry_hu,
        [F(1, 2000), F(1, 2000), F(1, 3000), F(1, 400)],
        [0.2629047, 0.0963646, 1.038e-5, 0.3088734], endpoints=True)
    qlo, qhi = entry_r["endK"]["lo"][2], entry_r["endK"]["hi"][2]
    tstar, mustar, F3face = c.face_data()
    hL_sym, hR_sym = c.sym_rat(entry_hl), c.sym_rat(entry_hu)
    faceL = sp.cancel(F3face.subs(c.h, hL_sym))
    faceR = sp.cancel(F3face.subs(c.h, hR_sym))
    neg_cov = c.bernstein_negative_cover(faceL, c.q0, F(0), F(1, 2))
    witness_q0 = F(1, 10)
    wval = sp.cancel(faceR.subs(c.q0, c.sym_rat(witness_q0)))
    witness = c.frac_rat(wval)
    tstarL = c.frac_rat(sp.cancel(tstar.subs(c.h, hL_sym)))
    mustarL = c.frac_rat(sp.cancel(mustar.subs(c.h, hL_sym)))
    # q=0 面精确验证 F0=F1=0
    FsI = c.system("I")[1]
    face_zero = {}
    for idx in (0, 1):
        val = sp.cancel(FsI[idx].subs({c.q: 0, c.t: c.sym_rat(tstarL),
                                       c.mu: c.sym_rat(mustarL), c.h: hL_sym}))
        face_zero[str(idx)] = bool(val == 0)
    entry = dict(
        hl=fs(entry_hl), hu=fs(entry_hu),
        krawczyk=entry_j,
        q_lo_interval=c.iv_json(qlo), q_hi_interval=c.iv_json(qhi),
        q_lo_negative=bool(qlo.hi < 0), q_hi_positive=bool(qhi.lo > 0),
        face=dict(tstar_left=fs(tstarL), mustar_left=fs(mustarL),
                  F0_F1_zero_at_left=face_zero,
                  left_h=fs(entry_hl), left_bernstein_neg=neg_cov,
                  right_h=fs(entry_hu), right_q0_witness=fs(witness_q0),
                  right_F3_witness=fs(witness),
                  right_positive=bool(witness > 0)),
    )
    print("entry", entry_j["inclusion"], entry_j["contraction_float"],
          "qlo", qlo.hi < 0, "qhi", qhi.lo > 0,
          "bern leaves", neg_cov.get("n_leaves"), "max", neg_cov.get("max_control_float"),
          "witness", float(witness))

    print("pair I...")
    pairI_j, pairI_r, pairI_x0 = build_fixed(
        "I", F(7587, 10000), F(7589, 10000),
        [F(1, 4000), F(1, 8000), F(1, 10000), F(1, 4000)],
        [0.31855, 0.06318, 0.0500, 0.3802], endpoints=True)
    pairI = dict(krawczyk=pairI_j, end_Y={})
    for tag, hv in (("lo", F(7587, 10000)), ("hi", F(7589, 10000))):
        yiv = c.eval_poly_box(c.Y, [c.t, c.q0, c.q, c.mu], hv, pairI_x0,
                              c.IV(hv, hv), pairI_r["endK"][tag])
        pairI["end_Y"][tag] = c.iv_json(yiv)
    print("pairI", pairI_j["inclusion"], pairI_j["contraction_float"],
          "Ylo", pairI["end_Y"]["lo"], "Yhi", pairI["end_Y"]["hi"])

    print("switch1 mixed...")
    sw1, sw1_r, sw1_x0 = build_mixed_switch(
        F(7587, 10000), F(7589, 10000),
        [F(1, 4000), F(1, 8000), F(1, 10000)], "h1")
    print("switch1", sw1["krawczyk"]["inclusion"], sw1["krawczyk"]["contraction_float"],
          "beta lo", sw1["end_beta"]["lo"], "hi", sw1["end_beta"]["hi"],
          "a+b box", sw1["box_alpha_plus_beta"])

    print("core mixed...")
    core = build_core()
    print("core leaves", core["n_leaves"], "splits", core["n_splits"], "secs", core["secs"])

    print("switch2 mixed...")
    sw2, sw2_r, sw2_x0 = build_mixed_switch(
        F(7961, 10000), F(7963, 10000),
        [F(1, 4000), F(1, 8000), F(1, 10000)], "h2")
    print("switch2", sw2["krawczyk"]["inclusion"], sw2["krawczyk"]["contraction_float"],
          "beta lo", sw2["end_beta"]["lo"], "hi", sw2["end_beta"]["hi"],
          "a+b box", sw2["box_alpha_plus_beta"])

    print("pair II...")
    pairII_j, pairII_r, pairII_x0 = build_fixed(
        "II", F(7961, 10000), F(7963, 10000),
        [F(1, 4000), F(1, 8000), F(1, 10000), F(1, 4000)],
        [0.2829, 0.0661, 0.0726, 0.4057], endpoints=True)
    pairII = dict(krawczyk=pairII_j, end_Y={})
    for tag, hv in (("lo", F(7961, 10000)), ("hi", F(7963, 10000))):
        yiv = c.eval_poly_box(c.Y, [c.t, c.q0, c.q, c.mu], hv, pairII_x0,
                              c.IV(hv, hv), pairII_r["endK"][tag])
        pairII["end_Y"][tag] = c.iv_json(yiv)
    print("pairII", pairII_j["inclusion"], pairII_j["contraction_float"],
          "Ylo", pairII["end_Y"]["lo"], "Yhi", pairII["end_Y"]["hi"])

    global_box = dict(
        h=c.IV(F(7587, 10000), F(7963, 10000)),
        t=c.IV(F(28, 100), F(32, 100)),
        q0=c.IV(F(61, 1000), F(68, 1000)),
        q=c.IV(F(45, 1000), F(77, 1000)),
    )
    # 确认所有混合盒/切换盒 K 盒在 global box 内
    def check_global(K_list):
        for iv, key in zip(K_list, ("t", "q0", "q")):
            if not global_box[key].contains(c.IV(F(iv[0]), F(iv[1]))):
                raise RuntimeError(f"K {key} {iv} outside global box {global_box[key]}")
    for leaf in core["leaves"]:
        check_global(leaf["K"])
    for sw in (sw1, sw2):
        check_global(sw["krawczyk"]["K"])
        for tag in ("lo", "hi"):
            check_global(sw["krawczyk"]["endK"][tag])
    for leaf in core["leaves"]:
        if not (F(leaf["hl"]) >= global_box["h"].lo and F(leaf["hu"]) <= global_box["h"].hi):
            raise RuntimeError("core h outside global")
    print("nonactive...")
    nonact = build_nonactive(diffs, global_box, P)
    print("nonactive", nonact["all_positive"], "min", float(F(nonact["min_lower"])),
          "tight", nonact["tight_index"], "secs", nonact["secs"])

    cert = dict(
        meta=dict(round="R19", title="一般 κ 对偶切换点严格夹逼与混合段活动集符号分解",
                  h_definition="h=κ-1", variables_order=["t", "q0", "q", "mu"],
                  note="所有数值定位仅用于 build；verify 仅做精确 Fraction/sympy 重算"),
        symbolic=sym,
        entry=entry,
        pair_I=pairI,
        switch1_mixed=sw1,
        core_mixed=core,
        switch2_mixed=sw2,
        pair_II=pairII,
        nonactive=dict(global_box={k: c.iv_json(v) for k, v in global_box.items()},
                       n_diff_classes=sym["n_diff_classes"], **nonact),
    )
    out = os.path.join(HERE, "r19_certificate.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(cert, fh, ensure_ascii=False, indent=1)
    print("wrote", out, os.path.getsize(out), "bytes")


if __name__ == "__main__":
    main()