# -*- coding: utf-8 -*-
"""R19 独立验证：只读 r19_certificate.json，用精确 Fraction/sympy 重算所有声明。

不做任何浮点优化/求解；不使用旧 ivutil（其 __pow__ 偶次幂不安全）。
"""
from __future__ import annotations

import json
import os
import sys
import time
from fractions import Fraction as F

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import r19_core as c  # noqa: E402
import policy_E as pe  # noqa: E402


def iv_from(lst):
    return c.IV(F(lst[0]), F(lst[1]))


def check(ok, msg, fails):
    if not ok:
        fails.append(msg)
    return bool(ok)


def compare_iv_record(rec, actual, fails, label):
    actual_s = [str(actual.lo), str(actual.hi)]
    check(rec == actual_s, f"{label}: interval mismatch rec={rec} act={actual_s}", fails)
    return actual


def compare_iv_list(rec, actual, fails, label):
    actual_s = [[str(x.lo), str(x.hi)] for x in actual]
    check(rec == actual_s, f"{label}: interval list mismatch", fails)


def compare_krawczyk(rec, res, fails, label, endpoints=False):
    check(rec["inclusion"] == bool(res["inclusion"]), f"{label}: inclusion mismatch", fails)
    check(res["inclusion"], f"{label}: Krawczyk inclusion FALSE", fails)
    check(rec["det"] == str(res["det"]), f"{label}: det mismatch", fails)
    check(rec["contraction"] == str(res["contraction"]), f"{label}: contraction mismatch", fails)
    check(res["contraction"] < 1, f"{label}: contraction >= 1", fails)
    check(all(res["in_box"]), f"{label}: in_box false", fails)
    compare_iv_list(rec["K"], res["K"], fails, label + ".K")
    compare_iv_list(rec["X"], res["X"], fails, label + ".X")
    if endpoints:
        for tag in ("lo", "hi"):
            compare_iv_list(rec["endK"][tag], res["endK"][tag], fails, f"{label}.endK.{tag}")
            check(rec["end_in"][tag] == res["end_in"][tag], f"{label}.end_in.{tag} mismatch", fails)
            check(all(res["end_in"][tag]), f"{label}.end_in.{tag} false", fails)
    return res


def rebuild_krawczyk(name, rec, fails, label, endpoints=False, do_compare=True):
    hl, hu, h0 = F(rec["hl"]), F(rec["hu"]), F(rec["h0"])
    x0 = [F(v) for v in rec["x0"]]
    radius = [F(v) for v in rec["radius"]]
    res = c.param_krawczyk(name, hl, hu, h0, x0, radius, endpoints=endpoints)
    if do_compare:
        compare_krawczyk(rec, res, fails, label, endpoints=endpoints)
    return res


def verify_symbolic(cert, fails):
    sym = cert["symbolic"]
    items = list(pe.all_E())
    groups = {}
    for d, r, e in items:
        e = sp.expand(e)
        groups.setdefault(e, []).append([list(d), list(r)])
    keys = [((0, 1), (0, 2, 1, 0)), ((0, 1), (3, 2, 1, 0)),
            ((0, 1), (3, 2, 1, 1)), ((0, 1), (0, 2, 1, 1))]
    Emap = {(tuple(d), tuple(r)): sp.expand(e) for d, r, e in items}
    P = {nm: Emap[k] for nm, k in zip(("P0", "P1", "P2", "P3"), keys)}
    check(len(items) == sym["n_policies"] == 960, "symbolic: n_policies", fails)
    check(len(groups) == sym["n_classes"] == 89, "symbolic: n_classes", fails)
    check(len(sym["active_classes"]) == 4, "symbolic: active_classes len", fails)
    active_exprs = []
    total_active = 0
    for a in sym["active_classes"]:
        nm = a["name"]
        e = P[nm]
        active_exprs.append(e)
        actual_members = groups.get(e, [])
        check(a["count"] == len(actual_members), f"symbolic: active {nm} count", fails)
        check(a["count"] == len(a["members"]), f"symbolic: active {nm} members len", fails)
        check(sorted(map(str, a["members"])) == sorted(map(str, actual_members)),
              f"symbolic: active {nm} members mismatch", fails)
        check([list(a["rep"][0]), list(a["rep"][1])] ==
              [list(keys[("P0", "P1", "P2", "P3").index(nm)][0]),
               list(keys[("P0", "P1", "P2", "P3").index(nm)][1])],
              f"symbolic: active {nm} rep", fails)
        total_active += a["count"]
    check(total_active == sym["n_active_policies"] == 18, "symbolic: n_active_policies", fails)
    check(len(set(active_exprs)) == 4, "symbolic: active expressions distinct", fails)
    nonactive_classes = [e for e in groups if e not in set(active_exprs)]
    check(len(nonactive_classes) == sym["n_nonactive_classes"] == 85,
          "symbolic: n_nonactive_classes", fails)
    check(sum(len(groups[e]) for e in nonactive_classes) == sym["n_nonactive_policies"] == 942,
          "symbolic: n_nonactive_policies", fails)
    check(bool(sp.expand(P["P0"] + P["P2"] - P["P1"] - P["P3"]) == 0)
          == sym["identity_P0_plus_P2_eq_P1_plus_P3"], "symbolic: identity check", fails)
    check(bool(sp.expand(P["P1"] - P["P0"] - c.X) == 0) == sym["X_eq_P1_minus_P0"],
          "symbolic: X check", fails)
    check(bool(sp.expand(P["P2"] - P["P0"] - c.Y) == 0) == sym["Y_eq_P2_minus_P0"],
          "symbolic: Y check", fails)
    check(bool(sp.expand(P["P3"] - (P["P0"] + c.Y - c.X)) == 0) == sym["P3_eq_P0_plus_Y_minus_X"],
          "symbolic: P3 relation", fails)
    diffs = {}
    for e in nonactive_classes:
        de = sp.expand(e - P["P0"])
        diffs.setdefault(de, []).extend(groups[e])
    diff_keys = sorted(diffs.keys(), key=lambda z: str(z))
    stored = sym["diff_classes"]
    check(len(diff_keys) == sym["n_diff_classes"] == len(stored) == 85,
          "symbolic: diff classes count", fails)
    total = 0
    for s, de in zip(stored, diff_keys):
        check(s["count"] == len(diffs[de]), f"symbolic: diff count idx mismatch", fails)
        check(s["rep"] in diffs[de], f"symbolic: diff rep not in class", fails)
        total += s["count"]
    check(total == 942, "symbolic: diff total count", fails)
    return P, diffs, diff_keys


def verify_entry(cert, fails):
    e = cert["entry"]
    res = rebuild_krawczyk("I_div", e["krawczyk"], fails, "entry", endpoints=True)
    qlo = res["endK"]["lo"][2]
    qhi = res["endK"]["hi"][2]
    compare_iv_record(e["q_lo_interval"], qlo, fails, "entry.q_lo")
    compare_iv_record(e["q_hi_interval"], qhi, fails, "entry.q_hi")
    check(e["q_lo_negative"] == bool(qlo.hi < 0) and qlo.hi < 0, "entry: q_lo not negative", fails)
    check(e["q_hi_positive"] == bool(qhi.lo > 0) and qhi.lo > 0, "entry: q_hi not positive", fails)
    tstar, mustar, F3face = c.face_data()
    hl, hr = F(e["face"]["left_h"]), F(e["face"]["right_h"])
    tL = c.frac_rat(sp.cancel(tstar.subs(c.h, c.sym_rat(hl))))
    mL = c.frac_rat(sp.cancel(mustar.subs(c.h, c.sym_rat(hl))))
    check(e["face"]["tstar_left"] == str(tL), "entry: tstar_left mismatch", fails)
    check(e["face"]["mustar_left"] == str(mL), "entry: mustar_left mismatch", fails)
    FsI = c.system("I")[1]
    for idx in (0, 1):
        val = sp.cancel(FsI[idx].subs({c.q: 0, c.t: c.sym_rat(tL),
                                       c.mu: c.sym_rat(mL), c.h: c.sym_rat(hl)}))
        check(val == 0 and e["face"]["F0_F1_zero_at_left"][str(idx)] is True,
              f"entry: F{idx} at q=0 face not zero", fails)
    faceL = sp.cancel(F3face.subs(c.h, c.sym_rat(hl)))
    faceR = sp.cancel(F3face.subs(c.h, c.sym_rat(hr)))
    neg_cov = c.bernstein_negative_cover(faceL, c.q0, F(0), F(1, 2))
    rec_neg = e["face"]["left_bernstein_neg"]
    check(neg_cov["all_negative"] and rec_neg["all_negative"] is True,
          "entry: left Bernstein not all negative", fails)
    check(rec_neg["n_leaves"] == neg_cov["n_leaves"], "entry: bernstein n_leaves mismatch", fails)
    check(rec_neg["max_control"] == neg_cov["max_control"], "entry: bernstein max mismatch", fails)
    check(rec_neg["leaves"] == neg_cov["leaves"], "entry: bernstein leaves mismatch", fails)
    check(F(neg_cov["max_control"]) < 0, "entry: bernstein max not negative", fails)
    wq0 = F(e["face"]["right_q0_witness"])
    wval = c.frac_rat(sp.cancel(faceR.subs(c.q0, c.sym_rat(wq0))))
    check(e["face"]["right_F3_witness"] == str(wval), "entry: right witness mismatch", fails)
    check(wval > 0 and e["face"]["right_positive"] is True, "entry: right witness not positive", fails)
    return res


def verify_pair(cert, name, key, fails):
    p = cert[key]
    res = rebuild_krawczyk(name, p["krawczyk"], fails, key, endpoints=True)
    hl, hu = F(p["krawczyk"]["hl"]), F(p["krawczyk"]["hu"])
    x0 = [F(v) for v in p["krawczyk"]["x0"]]
    for tag, hv in (("lo", hl), ("hi", hu)):
        yiv = c.eval_poly_box(c.Y, [c.t, c.q0, c.q, c.mu], hv, x0,
                              c.IV(hv, hv), res["endK"][tag])
        compare_iv_record(p["end_Y"][tag], yiv, fails, f"{key}.end_Y.{tag}")
    yl = iv_from(p["end_Y"]["lo"])
    yh = iv_from(p["end_Y"]["hi"])
    check(yl.lo > 0, f"{key}: Y at left not positive", fails)
    check(yh.hi < 0, f"{key}: Y at right not negative", fails)
    return res


def verify_switch(cert, key, fails):
    sw = cert[key]
    res = rebuild_krawczyk("mixed3", sw["krawczyk"], fails, key, endpoints=True)
    hl, hu = F(sw["krawczyk"]["hl"]), F(sw["krawczyk"]["hu"])
    h0 = F(sw["krawczyk"]["h0"])
    x0 = [F(v) for v in sw["krawczyk"]["x0"]]
    vs = [c.t, c.q0, c.q]
    for tag, hv in (("lo", hl), ("hi", hu)):
        al, be, den = c.alpha_beta_box(vs, hv, x0, c.IV(hv, hv), res["endK"][tag])
        check(be is not None, f"{key}.{tag}: den straddle", fails)
        if be is not None:
            compare_iv_record(sw["end_beta"][tag], be, fails, f"{key}.end_beta.{tag}")
            compare_iv_record(sw["end_alpha_plus_beta"][tag], al + be, fails,
                              f"{key}.end_alpha_plus_beta.{tag}")
            compare_iv_record(sw["end_den"][tag], den, fails, f"{key}.end_den.{tag}")
    al, be, den = c.alpha_beta_box(vs, h0, x0, c.IV(hl, hu), res["K"])
    check(be is not None, f"{key}.box: den straddle", fails)
    if be is not None:
        compare_iv_record(sw["box_beta"], be, fails, f"{key}.box_beta")
        compare_iv_record(sw["box_alpha_plus_beta"], al + be, fails, f"{key}.box_alpha_plus_beta")
    compare_iv_record(sw["box_den"], den, fails, f"{key}.box_den")
    bl, bh = iv_from(sw["end_beta"]["lo"]), iv_from(sw["end_beta"]["hi"])
    albl, albh = iv_from(sw["end_alpha_plus_beta"]["lo"]), iv_from(sw["end_alpha_plus_beta"]["hi"])
    # 权重菱形非 β 条件在整盒（含切换点）成立
    ab = iv_from(sw["box_alpha_plus_beta"])
    check(ab.lo > 0 and ab.hi < 1, f"{key}: alpha+beta box not in (0,1)", fails)
    if key == "switch1_mixed":
        check(bl.hi < 0, "switch1: beta left not negative", fails)
        check(bh.lo > 0, "switch1: beta right not positive", fails)
    else:
        check(bl.hi < 1, "switch2: beta left not <1", fails)
        check(bh.lo > 1, "switch2: beta right not >1", fails)
    for tag, abtag in (("lo", albl), ("hi", albh)):
        check(abtag.lo > 0 and abtag.hi < 1, f"{key}.{tag}: alpha+beta endpoint not in (0,1)", fails)
    return res


def verify_core(cert, P, diffs, diff_keys, fails):
    core = cert["core_mixed"]
    leaves = core["leaves"]
    a0, a1 = F(core["interval"][0]), F(core["interval"][1])
    check(len(leaves) == core["n_leaves"], "core: n_leaves mismatch", fails)
    check(F(leaves[0]["hl"]) == a0 and F(leaves[-1]["hu"]) == a1, "core: endpoints", fails)
    for i in range(len(leaves) - 1):
        check(F(leaves[i]["hu"]) == F(leaves[i + 1]["hl"]), f"core: gap at {i}", fails)
    vs = [c.t, c.q0, c.q]
    gb = {k: iv_from(v) for k, v in cert["nonactive"]["global_box"].items()}
    for idx, leaf in enumerate(leaves):
        hl, hu, h0 = F(leaf["hl"]), F(leaf["hu"]), F(leaf["h0"])
        check(hl < hu, f"core[{idx}]: h order", fails)
        res = rebuild_krawczyk("mixed3", leaf, fails, f"core[{idx}]", endpoints=False)
        for iv, k in zip(res["K"], ("t", "q0", "q")):
            check(gb[k].contains(iv), f"core[{idx}]: K {k} outside global box", fails)
        check(gb["h"].contains(c.IV(hl, hu)), f"core[{idx}]: h outside global box", fails)
        al, be, den = c.alpha_beta_box(vs, h0, [F(v) for v in leaf["x0"]],
                                       c.IV(hl, hu), res["K"])
        check(be is not None, f"core[{idx}]: den straddle", fails)
        if be is not None:
            compare_iv_record(leaf["alpha"], al, fails, f"core[{idx}].alpha")
            compare_iv_record(leaf["beta"], be, fails, f"core[{idx}].beta")
            compare_iv_record(leaf["alpha_plus_beta"], al + be, fails,
                              f"core[{idx}].alpha_plus_beta")
            check(be.lo > 0 and be.hi < 1, f"core[{idx}]: beta not in (0,1)", fails)
            check((al + be).lo > 0 and (al + be).hi < 1,
                  f"core[{idx}]: alpha+beta not in (0,1)", fails)
        compare_iv_record(leaf["den"], den, fails, f"core[{idx}].den")
    return leaves


def verify_nonactive(cert, P, diffs, diff_keys, fails):
    na = cert["nonactive"]
    gb = {k: iv_from(v) for k, v in na["global_box"].items()}
    box = {c.h: gb["h"], c.t: gb["t"], c.q0: gb["q0"], c.q: gb["q"]}
    point = [gb[k].mid() for k in ("h", "t", "q0", "q")]
    p_sym = {c.h: c.sym_rat(point[0]), c.t: c.sym_rat(point[1]),
             c.q0: c.sym_rat(point[2]), c.q: c.sym_rat(point[3])}
    p_f = {c.h: point[0], c.t: point[1], c.q0: point[2], c.q: point[3]}
    classes = na["classes"]
    check(len(classes) == len(diff_keys) == na["n_diff_classes"] == 85,
          "nonactive: class count mismatch", fails)
    min_lo = None
    tight = None
    for idx, (de, rec) in enumerate(zip(diff_keys, classes)):
        e = de + P["P0"]
        v0 = c.centered_form(sp.expand(e - P["P0"]), p_sym, p_f, box)
        v2 = c.centered_form(sp.expand(e - P["P2"]), p_sym, p_f, box)
        compare_iv_record(rec["p0"], v0, fails, f"nonactive[{idx}].p0")
        compare_iv_record(rec["p2"], v2, fails, f"nonactive[{idx}].p2")
        if rec["reference"] == "P0":
            chosen = v0
        elif rec["reference"] == "P2":
            chosen = v2
        else:
            chosen = None
        check(chosen is not None, f"nonactive[{idx}]: no reference", fails)
        if chosen is not None:
            compare_iv_record(rec["chosen"], chosen, fails, f"nonactive[{idx}].chosen")
            check(chosen.lo > 0, f"nonactive[{idx}]: not strictly positive", fails)
            if min_lo is None or chosen.lo < min_lo:
                min_lo, tight = chosen.lo, idx
    check(na["all_positive"] is True and min_lo is not None and min_lo > 0,
          "nonactive: all_positive false", fails)
    check(na["min_lower"] == str(min_lo), "nonactive: min_lower mismatch", fails)
    check(na["tight_index"] == tight, "nonactive: tight_index mismatch", fails)


def verify(verbose=True):
    t0 = time.time()
    with open(os.path.join(HERE, "r19_certificate.json"), encoding="utf-8") as fh:
        cert = json.load(fh)
    fails = []
    P, diffs, diff_keys = verify_symbolic(cert, fails)
    verify_entry(cert, fails)
    verify_pair(cert, "I", "pair_I", fails)
    sw1 = verify_switch(cert, "switch1_mixed", fails)
    leaves = verify_core(cert, P, diffs, diff_keys, fails)
    sw2 = verify_switch(cert, "switch2_mixed", fails)
    verify_pair(cert, "II", "pair_II", fails)
    verify_nonactive(cert, P, diffs, diff_keys, fails)
    # 切换盒 K/endK 也必须在 global box 内（非活动检验需要含所有混合根）
    gb = {k: iv_from(v) for k, v in cert["nonactive"]["global_box"].items()}
    for tag, sw in (("switch1", sw1), ("switch2", sw2)):
        for iv, k in zip(sw["K"], ("t", "q0", "q")):
            check(gb[k].contains(iv), f"{tag}: K {k} outside global box", fails)
        for et in ("lo", "hi"):
            for iv, k in zip(sw["endK"][et], ("t", "q0", "q")):
                check(gb[k].contains(iv), f"{tag}.{et}: endK {k} outside global box", fails)
    ok = not fails
    summary = dict(
        ok=ok, n_fail=len(fails), fails=fails[:40],
        n_policies=cert["symbolic"]["n_policies"],
        n_classes=cert["symbolic"]["n_classes"],
        n_active_policies=cert["symbolic"]["n_active_policies"],
        n_nonactive_policies=cert["symbolic"]["n_nonactive_policies"],
        n_diff_classes=cert["symbolic"]["n_diff_classes"],
        n_core_leaves=len(leaves),
        core_interval=cert["core_mixed"]["interval"],
        entry_H=[cert["entry"]["hl"], cert["entry"]["hu"]],
        switch1_H=[cert["switch1_mixed"]["krawczyk"]["hl"], cert["switch1_mixed"]["krawczyk"]["hu"]],
        switch2_H=[cert["switch2_mixed"]["krawczyk"]["hl"], cert["switch2_mixed"]["krawczyk"]["hu"]],
        nonactive_min_lower=cert["nonactive"]["min_lower"],
        nonactive_tight_index=cert["nonactive"]["tight_index"],
        seconds=time.time() - t0,
    )
    if verbose:
        print(json.dumps(summary, ensure_ascii=False, indent=1))
    return summary


if __name__ == "__main__":
    s = verify(verbose=True)
    sys.exit(0 if s["ok"] else 1)