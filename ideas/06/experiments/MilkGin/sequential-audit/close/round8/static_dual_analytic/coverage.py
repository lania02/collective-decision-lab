# -*- coding: utf-8 -*-
"""R8 Krawczyk 覆盖：逐样本调盒半径，记录包含状态、收缩因子、可达 h 半宽。

乘子系统 (t,q0,q,mu)。点盒：h 退化；区间盒：h∈[hc-dh,hc+dh]，X 覆盖根漂移。
"""
import os, sys, json
import numpy as np
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, EXP)
import kkt_mu  # noqa: E402
import krawczyk_mu as kmu  # noqa: E402
from ivutil import IV  # noqa: E402

SAMPLES = {"I": [0.70, 0.72, 0.75, 0.76], "II": [0.80, 0.85, 0.90, 1.00]}
GUESSES = {"I": [0.30, 0.07, 0.045, 0.63], "II": [0.31, 0.05, 0.09, 0.55]}
RADII = [(0.003, 0.0015, 0.002, 0.015), (0.002, 0.001, 0.0012, 0.01),
         (0.001, 0.0005, 0.0006, 0.005)]
DHS = [0.005, 0.002, 0.001]


def best_point(regime, hf):
    x, cost, _ = kkt_mu.numeric_root(regime, hf, GUESSES[regime])
    best = None
    for r in RADII:
        res = kmu.krawczyk(regime, hf, x, r)
        if res["inclusion"]:
            best = (r, res)
            break
    return x, cost, best


def best_interval(regime, hf, x, r):
    """在点盒可行前提下，尝试 h 半宽 dh；X 半径按漂移放大。"""
    for dh in DHS:
        h_iv = IV(hf - dh, hf + dh)
        rw = tuple(r[k] + dh * 4 for k in range(4))  # 覆盖根漂移的宽松放大
        res = kmu.krawczyk(regime, hf, x, rw, h_iv=h_iv)
        if res["inclusion"]:
            return dh, rw, res
    return 0.0, r, None


def main():
    out = {"note": "Krawczyk 点盒唯一性；h 半宽为区间连续性尝试。Y 为浮点近似逆，J 区间为 Fraction 扩张。",
           "points": {}}
    for regime, hs in SAMPLES.items():
        out["points"][regime] = {}
        for hf in hs:
            x, cost, bp = best_point(regime, hf)
            if bp is None:
                out["points"][regime][str(hf)] = dict(root=x, cost=cost, inclusion=False)
                print(f"[{regime}] h={hf}: inclusion FAIL (cost={cost:.1e})")
                continue
            r, res = bp
            dh, rw, ires = best_interval(regime, hf, x, r)
            out["points"][regime][str(hf)] = dict(
                root=x, cost=cost, inclusion=True, radius=list(r),
                contraction=res["contraction"], cond=res["cond"], g0_norm=res["g0_norm"],
                h_halfwidth=dh, interval_inclusion=ires is not None,
                interval_radius=list(rw) if ires else None,
                interval_contraction=ires["contraction"] if ires else None)
            print(f"[{regime}] h={hf}: incl OK cond={res['cond']:.1f} "
                  f"contract={np.round(res['contraction'],3)} dh={dh}")
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(out, open(os.path.join(here, "krawczyk_coverage.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
