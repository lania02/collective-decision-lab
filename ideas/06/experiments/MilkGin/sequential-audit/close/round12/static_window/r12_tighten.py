# -*- coding: utf-8 -*-
"""R12 补强：把静态 ψ 窗口右端 1.6675 从 BORDERLINE 推到 STRICT。

做法：在 R12 的 Taylor3 外包络 + 单调顶点精确上界之上，不再“全部闭盒即停”，
而是保留所有闭叶的上界最大堆，反复分裂当前最劣叶，直到最劣上界低于 ψ-δ
（本轮 δ=1.6e-7）或叶数超限。证明链全部 Fraction；数值仅作候选定位。

入口：python r12_tighten.py
输出：cert_r12_tight.json
"""
import os
import sys
import json
import heapq
import time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(EXP, "close", "round9", "static_window"))

import r12_common as C12  # noqa: E402
import r12_core as C12C    # noqa: E402
import cert_core as C9     # noqa: E402

TARGET_MARGIN = F(16, 10 ** 8)   # 1.6e-7，高于 R12 的 STRICT 门限 1e-7
STRICT_GATE = F(1, 10 ** 7)


def classify(box, h, polys):
    """盒在 D 外返回 outside；落在单一 chamber 返回叶上界；跨腔室返回 split。"""
    if C9.outside_D(box, h):
        return None, "outside"
    for ch, poly in polys.items():
        if C9.contains_chamber(box, ch):
            hi, lo, detail = C12C.taylor_env(poly, box, h)
            gi = C12C.gradient_interval(poly, box)
            mono = C12C._monotone(gi)
            verts = C12C.feasible_vertices_exact(box, h)
            vhi, varg, vall = C12C.vertex_eval(poly, verts)
            mode = "taylor3"
            if mono is not None and vhi is not None:
                hi = vhi
                mode = "vertex-monotone"
            return dict(box=box, ch=ch, hi=hi, vhi=vhi, mode=mode,
                        nverts=len(vall), vert_top=[(str(v), str(val)) for val, v in
                                                    sorted(vall, key=lambda z: -z[0])[:3]]), "leaf"
    return None, "split"


def tighten(kappa, wd, wp, target_margin=TARGET_MARGIN, max_leaves=20000):
    h = kappa - 1
    psi = C12.psi_of(h)
    target = psi - target_margin
    polys = C12.polys_f(wd, wp)
    stack = [((F(0), F(1)), (F(0), F(1)), (F(0), F(1)))]
    heap = []
    counter = 0
    nsplit = 0
    leaves = 0

    def push_children(box):
        nonlocal nsplit
        nsplit += 1
        for b in C9.split(box):
            stack.append(b)

    while True:
        while stack:
            box = stack.pop()
            info, status = classify(box, h, polys)
            if status == "outside":
                continue
            if status == "split":
                push_children(box)
                continue
            counter += 1
            heapq.heappush(heap, (-info["hi"], counter, info))
            leaves += 1
        if not heap:
            raise RuntimeError("empty feasible leaf partition")
        neg_hi, _, info = heap[0]
        max_hi = -neg_hi
        if max_hi <= target:
            break
        if leaves >= max_leaves:
            return dict(ok=False, nsplit=nsplit, leaves=leaves,
                        worst_hi=str(max_hi), psi=str(psi),
                        margin=str(psi - max_hi), target_margin=str(target_margin))
        heapq.heappop(heap)
        leaves -= 1
        push_children(info["box"])

    worst = heap[0][2]
    margin = psi - max_hi
    return dict(
        ok=bool(margin >= STRICT_GATE),
        kappa=str(kappa), h=str(h), wd=str(wd), wp=str(wp),
        psi=str(psi), worst_hi=str(max_hi), margin=str(margin),
        margin_float=float(margin), target_margin=str(target_margin),
        strict_gate=str(STRICT_GATE), nsplit=nsplit, leaves=leaves,
        worst_ch=worst["ch"], worst_mode=worst["mode"],
        worst_box=[[str(x) for x in iv] for iv in worst["box"]],
        worst_vert_hi=str(worst["vhi"]) if worst["vhi"] is not None else None,
        worst_nverts=worst["nverts"], worst_vert_top=worst["vert_top"],
        algorithm="R12 Taylor3/monotone leaf upper bound + max-heap refinement; exact Fraction",
    )


def main():
    t0 = time.time()
    out = tighten(F("1.6675"), F(42, 131), F(5, 393))
    out["elapsed_sec"] = round(time.time() - t0, 2)
    path = os.path.join(HERE, "cert_r12_tight.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1))
    if not out["ok"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()