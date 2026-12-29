# -*- coding: utf-8 -*-
"""R9 数值探查（仅找候选，不进结论）：h 网格上 KKT 根、活动集、近紧策略 slack 结构。"""
import os, sys, json
import numpy as np

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
sys.path.insert(0, EXP)
sys.path.insert(0, R8)

import kkt_mu  # noqa: E402
import fast_eval  # noqa: E402

guess = {"I": [0.30, 0.07, 0.045, 0.63], "II": [0.31, 0.05, 0.09, 0.55]}


def probe(regime, hf):
    x, cost, fun = kkt_mu.numeric_root(regime, hf, guess[regime])
    J = kkt_mu.j_num(regime, x, hf)
    cond = float(np.linalg.cond(J))
    fam = fast_eval.optimize(hf)
    E, meta = fast_eval.all_E(hf, fam["t"], fam["q0"], fam["q"])
    order = np.argsort(E)
    tight = [(meta[i], float(E[i])) for i in order[:12]]
    out_tight = []
    for (d, rule), v in tight:
        out_tight.append([list(d), list(rule), round(v, 6)])
    return dict(x=[round(v, 6) for v in x], cost=cost, cond=cond,
                t=fam["t"], q0=fam["q0"], q=fam["q"], L=fam["L"],
                tight=out_tight)


def main():
    rows = {}
    for regime, hs in [("I", [0.70, 0.71, 0.72, 0.73, 0.74, 0.75, 0.76, 0.77, 0.78, 0.79]),
                       ("II", [0.80, 0.82, 0.85, 0.88, 0.90, 0.92, 0.95, 0.98, 1.00])]:
        rows[regime] = {}
        for hf in hs:
            try:
                r = probe(regime, hf)
                rows[regime][str(hf)] = r
                print(f"[{regime}] h={hf}: root={r['x']} cost={r['cost']:.2e} cond={r['cond']:.1f} "
                      f"L={r['L']:.5f} q0={r['q0']:.5f}")
                for d, rule, v in r["tight"][:8]:
                    print("    ", d, rule, f"{v:.6f}")
            except Exception as e:
                rows[regime][str(hf)] = dict(error=str(e))
                print(f"[{regime}] h={hf}: ERROR {e}")
    json.dump(rows, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe_r9.json"),
                         "w", encoding="utf-8"), indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
