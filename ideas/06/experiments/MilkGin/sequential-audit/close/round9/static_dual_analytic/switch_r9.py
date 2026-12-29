# -*- coding: utf-8 -*-
"""R9 切换点细网格（[数值]，非严格证书）：entry(q 0→正) 与 I→II 切换。

仅用 float 优化器定位；严格夹逼未闭合，结果在 RESULT.md 标注 [未闭合]。
"""
import os, sys, json
import numpy as np

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8)
import fast_eval  # noqa: E402


def psi(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + 2 / 81


def family(h):
    o = fast_eval.optimize(h)
    E, meta = fast_eval.all_E(h, o["t"], o["q0"], o["q"])
    acts = [meta[i] for i in np.where(E <= E.min() + 1e-9)[0]]
    a11 = sorted({int(r[3]) for _, r in acts if len(r) == 4})
    regime = "II" if any(a in (1, 2) for a in a11) else "I"
    return dict(t=o["t"], q0=o["q0"], q=o["q"], L=o["L"], regime=regime,
                n=len(acts), a11=a11)


def grid(lo, hi, n):
    return [round(lo + (hi - lo) * i / n, 5) for i in range(n + 1)]


def main():
    entry = {}
    for k in grid(1.685, 1.705, 20):
        f = family(k - 1)
        entry[str(k)] = f
        print(f"entry k={k}: q={f['q']:.5f} regime={f['regime']} n={f['n']} L={f['L']:.5f}")

    switch = {}
    for k in grid(1.74, 1.82, 32):
        f = family(k - 1)
        switch[str(k)] = f
        print(f"switch k={k}: regime={f['regime']} n={f['n']} a11={f['a11']} L={f['L']:.5f}")

    psi_tab = {}
    for k in [1.65, 1.66, 1.68, 1.69, 1.70, 1.72, 1.75, 1.78, 1.80, 1.85, 1.90, 2.00]:
        f = family(k - 1)
        psi_tab[str(k)] = dict(L=f["L"], psi=psi(k - 1), gap=f["L"] - psi(k - 1))

    here = os.path.dirname(os.path.abspath(__file__))
    json.dump({"entry": entry, "switch": switch, "psi": psi_tab},
              open(os.path.join(here, "switch_r9.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
