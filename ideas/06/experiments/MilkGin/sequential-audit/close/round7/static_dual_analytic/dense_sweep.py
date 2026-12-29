# -*- coding: utf-8 -*-
"""R7 稠密数值采样（[数值]，非精确证书）：40 个 κ 等距点族内优化，记录 L/c、参数、活动集。"""
import os, json
import numpy as np
import fast_eval

KS = [round(1.65 + 0.01 * i, 2) for i in range(36)] + [1.95, 2.00]


def regime_of(acts):
    a11 = sorted({int(r[3]) for _, r in acts if len(r) == 4})
    if not any(a in (1, 2) for a in a11):
        return "I"
    return "II"


def main():
    rows = {}
    for k in KS:
        o = fast_eval.optimize(k - 1)
        E, meta = fast_eval.all_E(k - 1, o["t"], o["q0"], o["q"])
        acts = [meta[i] for i in np.where(E <= E.min() + 1e-9)[0]]
        rows[str(k)] = dict(kappa=k, t=o["t"], q0=o["q0"], q=o["q"],
                            L=o["L"], n_active=len(acts), regime=regime_of(acts))
        print(f"k={k}: L/c={o['L']:.6f} t={o['t']:.4f} q0={o['q0']:.4f} q={o['q']:.4f} {regime_of(acts)}")
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(rows, open(os.path.join(here, "dense_sweep.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
