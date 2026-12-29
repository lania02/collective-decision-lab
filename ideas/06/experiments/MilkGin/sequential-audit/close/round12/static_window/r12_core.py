# -*- coding: utf-8 -*-
"""R12 严格证书核心：在 R11 Taylor3 外包围之上，补单调方向剪枝与可行顶点精确求值。

相对 R11（r11_core.py，只读复用）：
  1. 保留 R10/R11 三阶精确 Taylor 外包围（fc + ∇f(c)·y + ½yᵀH(c)y + R₃，余项精确）。
  2. 梯度区间符号（线性梯度逐项 Fraction 区间扩张）：若盒内每个坐标梯度均单侧定号，
     则 f 在盒∩D 上逐坐标单调，最大值落在可行顶点；用可行顶点 Fraction 精确求值作为
     该盒上界（sound：单调函数在盒多面体顶点取最大）。
  3. 可行顶点（盒角 + D 面交点）逐点 Fraction 精确求值，记录顶点精确上界 vert_hi（诊断）。

证明链全部 Fraction；浮点/网格/LP 只在探针脚本内找候选，不进本模块。
"""
import os, sys, itertools
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(EXP, "close", "round11", "static_window"))
sys.path.insert(0, os.path.join(EXP, "close", "round10", "static_window"))
sys.path.insert(0, os.path.join(EXP, "close", "round9", "static_window"))

import r12_common as C12  # noqa: E402
import r10_core as C10C   # 只读复用 R10 Taylor3/区间算术
import cert_core as C9    # 只读复用 R9 顶点枚举/可行域判定

CHAM = C12.CHAM


def gradient_interval(poly, box):
    """梯度在盒上的区间外包围（梯度为线性，逐项 Fraction 区间扩张）。"""
    gi = []
    for t in range(3):
        lo = hi = F(0)
        for (a, b, c), v in poly.items():
            exp = [a, b, c]
            if exp[t] == 0:
                continue
            coef = v * exp[t]
            exp[t] -= 1
            iv = (F(1), F(1))
            for q in range(3):
                if exp[q]:
                    iv = C10C.iv_mul(iv, C10C.iv_pow(box[q], exp[q]))
            term = C10C.iv_mul((coef, coef), iv)
            lo += term[0]; hi += term[1]
        gi.append((lo, hi))
    return gi


def _monotone(gi):
    """每坐标梯度单侧定号 → 逐坐标单调；返回 '+' / '-' / None。"""
    signs = []
    for lo, hi in gi:
        if lo >= 0:
            signs.append("+")
        elif hi <= 0:
            signs.append("-")
        else:
            return None
    return signs


def feasible_vertices_exact(box, h):
    """盒∩D 的全部可行顶点（盒角 + D 面交点），去重，Fraction 精确。"""
    out = []
    seen = set()
    for combo in itertools.product(*box):
        if all(combo[j] + combo[k] - combo[i] <= h for i in range(3)
               for j, k in [[t for t in range(3) if t != i]]):
            if combo not in seen:
                seen.add(combo); out.append(combo)
    for v in C9.feasible_vertices(box, h):
        if v not in seen:
            seen.add(v); out.append(v)
    return out


def vertex_eval(poly, verts):
    """可行顶点逐点精确求值；返回 (max, argmax, 全部 (值, 点))。"""
    vals = [(C12.peval(poly, v), v) for v in verts]
    if not vals:
        return None, None, []
    i = max(range(len(vals)), key=lambda z: vals[z][0])
    return vals[i][0], vals[i][1], vals


def taylor_env(poly, box, h):
    return C10C.taylor3_eval(poly, box, h)


def certify(wd, wp, kappa, max_boxes=300000, nonstrict=False, verbose=False):
    """Taylor3 外包围 + 单调顶点精确上界 B&B；同时记录最劣盒的顶点精确上界。

    nonstrict=False：闭盒判据 hi < ψ（严格）；nonstrict=True：hi ≤ ψ（等式点非严格）。
    """
    h = kappa - 1
    psi = C12.psi_of(h)
    polys = C12.polys_f(wd, wp)
    stack = [((F(0), F(1)), (F(0), F(1)), (F(0), F(1)))]
    nsplit = nleaf = 0
    worst = None
    cmp_op = (lambda hi: hi <= psi) if nonstrict else (lambda hi: hi < psi)
    while stack:
        box = stack.pop()
        if C9.outside_D(box, h):
            continue
        done = False
        for ch, poly in polys.items():
            if C9.contains_chamber(box, ch):
                hi, lo, detail = taylor_env(poly, box, h)
                mode = "taylor3"
                gi = gradient_interval(poly, box)
                mono = _monotone(gi)
                verts = feasible_vertices_exact(box, h)
                vhi, varg, vall = vertex_eval(poly, verts)
                if mono is not None and vhi is not None:
                    # 单调盒：顶点精确上界（sound），取代 Taylor3 二次/三次区间余量
                    hi = vhi
                    mode = "vertex-monotone"
                if cmp_op(hi):
                    done = True; nleaf += 1
                    if worst is None or hi > worst[0]:
                        worst = (hi, box, ch, poly, detail, vhi, varg, vall, mode)
                break
        if done:
            continue
        if nsplit >= max_boxes:
            return dict(ok=False, nsplit=nsplit, nleaf=nleaf,
                        worst=None if worst is None else float(worst[0]),
                        psi=float(psi), open_boxes=len(stack))
        for b in C9.split(box):
            stack.append(b)
        nsplit += 1
        if verbose and nsplit % 5000 == 0:
            wh = None if worst is None else float(worst[0])
            print(f"  R12 κ={float(kappa)} split={nsplit} open={len(stack)} worst={wh}", flush=True)

    wbox = None; wdetail = None; vinfo = None; wmode = None
    if worst is not None:
        hi, box, ch, poly, detail, vhi, varg, vall, mode = worst
        wbox = [[str(x) for x in iv] for iv in box]
        d = detail
        wdetail = dict(
            c=[str(x) for x in d["c"]], fc=str(d["fc"]),
            gc=[str(x) for x in d["gc"]], qhi=str(d["qhi"]), qlo=str(d["qlo"]),
            rhi=str(d["rhi"]), rlo=str(d["rlo"]))
        wmode = mode
        vinfo = dict(
            vert_hi=None if vhi is None else str(vhi),
            vert_arg=None if varg is None else [str(x) for x in varg],
            nverts=len(vall),
            vert_top=[(str(v), str(val)) for val, v in
                      sorted(vall, key=lambda z: -z[0])[:3]])
    return dict(ok=True, nsplit=nsplit, nleaf=nleaf,
                worst_hi=None if worst is None else float(worst[0]),
                vert_hi=None if worst is None or worst[5] is None else float(worst[5]),
                psi=float(psi),
                margin=None if worst is None else float(psi - worst[0]),
                vert_margin=None if worst is None or worst[5] is None else float(psi - worst[5]),
                worst_ch=None if worst is None else worst[2],
                worst_mode=wmode, worst_box=wbox, worst_detail=wdetail, vert_info=vinfo)
