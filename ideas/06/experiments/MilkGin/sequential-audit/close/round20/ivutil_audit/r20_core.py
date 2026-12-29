# -*- coding: utf-8 -*-
"""R20 公共检查核：固定 IV.__pow__ 后的区间算术单元测试与 R8/R11/R12 存量证书重认证。

只做确定性检查；不调用任何浮点优化器、不改写文件。
R12 `switch_r12.json` 的旧 `inclusion=true` 记录按存储的精确有理根与 q 盒半径重验：
旧 ivutil 对跨零偶次幂漏掉 0，可能把真实包含误报为 true；修复后以重验结果为准。
"""
import os
import sys
import json
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
R11 = os.path.join(EXP, "close", "round11", "static_dual_analytic")
R12 = os.path.join(EXP, "close", "round12", "static_dual_analytic")
for _p in (R12, R11, R9, R8, EXP):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import sympy as sp  # noqa: E402
import ivutil  # noqa: E402
from ivutil import IV, iev  # noqa: E402
import rigid  # noqa: E402
import krawczyk_mu as kmu  # noqa: E402
import cert_e  # noqa: E402

# R11/R12 入口细盒的 q 半径（与 switch11.py / switch12.py 一致）
QB = {
    "kkt": 0.0003,
    "kkt_fine": 0.0001,
    "kkt_vfine": 0.00005,
}


def unit_tests():
    """返回 (通过数, 失败列表, 明细)。全部使用 Fraction 精确断言。"""
    cases = [
        ("cross zero square", (-1, 1), 2, (0, 1)),
        ("cross zero asymmetric square", (-2, 1), 2, (0, 4)),
        ("negative-only square", (-3, -2), 2, (4, 9)),
        ("positive quartic", (2, 3), 4, (16, 81)),
        ("cross zero quartic", (-1, 2), 4, (0, 16)),
        ("cross zero cube", (-1, 1), 3, (-1, 1)),
        ("negative cube", (-2, -1), 3, (-8, -1)),
        ("zero power", (-2, 3), 0, (1, 1)),
        ("degenerate zero square", (0, 0), 2, (0, 0)),
        ("rational cross zero square", (F(-1, 2), F(3, 2)), 2, (0, F(9, 4))),
        ("rational negative square", (F(-5, 3), F(-1, 2)), 2, (F(1, 4), F(25, 9))),
        ("rational positive square", (F(1, 2), F(5, 3)), 2, (F(1, 4), F(25, 9))),
        ("wide cross zero sixth", (-2, 1), 6, (0, 64)),
    ]
    fails = []
    details = []
    for name, (lo, hi), n, want in cases:
        y = IV(lo, hi) ** n
        got = (y.lo, y.hi)
        ok = got == (F(want[0]), F(want[1]))
        details.append(dict(name=name, lo=str(lo), hi=str(hi), n=n,
                            got=[str(got[0]), str(got[1])],
                            want=[str(want[0]), str(want[1])], ok=ok))
        if not ok:
            fails.append((name, got, want))

    # sympy 递归求值回归：旧库会把 (x-1)^2 on [-1,3] 误算为 [4,4]
    x = sp.Symbol("x")
    expr_cases = [
        ("(x-1)^2 on [-1,3]", (x - 1) ** 2, IV(-1, 3), (0, 4)),
        ("x^2 on [-1,2]", x ** 2, IV(-1, 2), (0, 4)),
        ("(x^2-1)^2 on [-2,2]", (x ** 2 - 1) ** 2, IV(-2, 2), (0, 9)),
    ]
    for name, e, box, want in expr_cases:
        y = iev(e, {x: box})
        got = (y.lo, y.hi)
        ok = got == (F(want[0]), F(want[1]))
        details.append(dict(name="iev " + name, got=[str(got[0]), str(got[1])],
                            want=[str(want[0]), str(want[1])], ok=ok))
        if not ok:
            fails.append((name, got, want))

    # 确定性抽样单调性检查：随机种子固定，验证每个样本 x^n 落入返回区间
    samples = [F(-5, 3), F(-1, 2), F(0), F(1, 3), F(7, 5)]
    for name, (lo, hi), n, _ in cases:
        box = IV(lo, hi) ** n
        for v in samples:
            if F(lo) <= v <= F(hi):
                if not (box.lo <= v ** n <= box.hi):
                    fails.append((name + " sample", v, box))
    return run_summary(details, fails)


def run_summary(details, fails):
    return dict(n=len(details), n_fail=len(fails), all_ok=(not fails), details=details,
                failures=[list(map(str, f)) for f in fails])


def _h0_from_float(hf):
    return F(hf).limit_denominator(10 ** 6)


def recheck_switch_entry(path, tags):
    """按存储的精确有理根 + 固定 IV 重算每组读入 entry 记录的 Krawczyk 包含。"""
    d = json.load(open(path, encoding="utf-8"))
    rows = []
    for k, v in sorted(d["entry"].items(), key=lambda kv: float(kv[0])):
        hf = float(k) - 1.0
        h0 = _h0_from_float(hf)
        h_iv = IV(hf - 0.005, hf + 0.005)
        for tag in tags:
            row = v[tag]
            x0 = [F(s) for s in row["root"]]
            radius = (0.0005, 0.00025, QB[tag], 0.0025)
            J0 = rigid.exact_J("I", h0, x0)
            Y, det = rigid.exact_inv(J0)
            kr = rigid.krawczyk("I", h0, x0, radius, h_iv=h_iv, Y=Y, J0=J0)
            rows.append(dict(k=str(k), tag=tag, sign=row["sign"],
                             stored=bool(row["inclusion"]),
                             computed=bool(kr["inclusion"])))
    return d, rows


def bracket_from_rows(rows):
    out = {}
    for tag in QB:
        ks = [r["k"] for r in rows if r["tag"] == tag
              and r["sign"] == "positive" and r["computed"]]
        out[tag + "_inc_first"] = min(ks, key=float) if ks else None
    return out


def recheck_r8():
    cov = json.load(open(os.path.join(R8, "krawczyk_coverage.json"), encoding="utf-8"))
    ce = json.load(open(os.path.join(R8, "cert_e.json"), encoding="utf-8"))
    kp = []
    for regime, pts in cov["points"].items():
        for hk, rec in pts.items():
            if not rec.get("inclusion"):
                continue
            hf = float(hk)
            kr = kmu.krawczyk(regime, hf, rec["root"], rec["radius"])
            ik = None
            if rec.get("interval_inclusion"):
                dh = rec["h_halfwidth"]
                ik = kmu.krawczyk(regime, hf, rec["root"], rec["interval_radius"],
                                  h_iv=IV(hf - dh, hf + dh))["inclusion"]
            kp.append(dict(regime=regime, h=hk, point_inclusion=kr["inclusion"],
                           interval_inclusion=ik))
    slack_rows = []
    for regime, pts in ce.items():
        for hk, rec in pts.items():
            c = cov["points"][regime][hk]
            hf = float(hk)
            ev = cert_e.interval_eval(c["root"][:3], c["radius"], hf)
            ev.sort(key=lambda z: z[2])
            slack = [lo - rec["L"] for _, _, lo, _ in ev[6:]]
            n = sum(1 for s in slack if s >= 0)
            mn = float(min(slack))
            med = float(sorted(slack)[len(slack) // 2]) if len(slack) % 2 else float(
                (sorted(slack)[len(slack) // 2 - 1] + sorted(slack)[len(slack) // 2]) / 2)
            # 用整数公式复刻 numpy.median 的偶数中点
            ss = sorted(slack)
            if len(ss) % 2 == 0:
                med = float((ss[len(ss) // 2 - 1] + ss[len(ss) // 2]) / 2)
            slack_rows.append(dict(regime=regime, h=hk, n_slack=n,
                                   n_slack_stored=rec["n_slack_cert"],
                                   min_slack=mn, min_slack_stored=rec["min_slack"],
                                   median_slack=med, median_slack_stored=rec["median_slack"],
                                   ok=(n == rec["n_slack_cert"]
                                       and abs(mn - rec["min_slack"]) <= 1e-12
                                       and abs(med - rec["median_slack"]) <= 1e-12)))
    ok_kp = all(r["point_inclusion"] for r in kp) and all(
        r["interval_inclusion"] for r in kp if r["interval_inclusion"] is not None)
    return dict(krawczyk_points=len(kp), krawczyk_ok=ok_kp, krawczyk_details=kp,
                cert_e_rows=len(slack_rows), cert_e_ok=all(r["ok"] for r in slack_rows),
                cert_e_details=slack_rows)


def recheck_r11_switch():
    d, rows = recheck_switch_entry(os.path.join(R11, "switch_r11.json"), ("kkt", "kkt_fine"))
    flips = [r for r in rows if r["stored"] != r["computed"]]
    return dict(rows=len(rows), stored_true=sum(r["stored"] for r in rows),
                computed_true=sum(r["computed"] for r in rows),
                n_flips=len(flips), flips=flips, all_match=(not flips))


def recheck_r12_switch():
    d, rows = recheck_switch_entry(
        os.path.join(R12, "switch_r12.json"), ("kkt", "kkt_fine", "kkt_vfine"))
    flips = [r for r in rows if r["stored"] != r["computed"]]
    return dict(rows=len(rows), stored_true=sum(r["stored"] for r in rows),
                computed_true=sum(r["computed"] for r in rows),
                n_flips=len(flips), flips=flips,
                bracket=bracket_from_rows(rows),
                all_match=(not flips))