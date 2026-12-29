# -*- coding: utf-8 -*-
"""R8 切换点细网格数值夹逼 + L(h) vs psi(h) 对照（[数值]，非证书）。"""
import os, sys, json
import numpy as np
import fast_eval  # noqa: E402

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, EXP)


def psi(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + 2 / 81


def family(h):
    o = fast_eval.optimize(h)
    E, meta = fast_eval.all_E(h, o["t"], o["q0"], o["q"])
    acts = [meta[i] for i in np.where(E <= E.min() + 1e-9)[0]]
    a11 = sorted({int(r[3]) for _, r in acts if len(r) == 4})
    regime = "II" if any(a in (1, 2) for a in a11) else "I"
    return dict(t=o["t"], q0=o["q0"], q=o["q"], L=o["L"], regime=regime, n=len(acts))


def fine(lo, hi, n):
    return [round(lo + (hi - lo) * i / n, 4) for i in range(n + 1)]


def main():
    # 对角进入：q 由 0 变正
    entry = {}
    for k in fine(1.685, 1.705, 10):
        f = family(k - 1)
        entry[str(k)] = f
        print(f"entry k={k}: q={f['q']:.5f} regime={f['regime']}")

    # I->II 切换
    switch = {}
    for k in fine(1.77, 1.81, 16):
        f = family(k - 1)
        switch[str(k)] = f
        print(f"switch k={k}: regime={f['regime']} n={f['n']} L={f['L']:.5f}")

    # L vs psi（R7 证书点）
    psi_tab = {}
    for k in [1.65, 1.66, 1.68, 1.69, 1.70, 1.72, 1.75, 1.78, 1.80, 1.85, 1.90, 2.00]:
        f = family(k - 1)
        psi_tab[str(k)] = dict(L=f["L"], psi=psi(k - 1), gap=f["L"] - psi(k - 1))
        print(f"psi k={k}: L={f['L']:.6f} psi={psi(k-1):.6f} gap={f['L']-psi(k-1):.6f}")

    here = os.path.dirname(os.path.abspath(__file__))
    json.dump({"entry": entry, "switch": switch, "psi": psi_tab},
              open(os.path.join(here, "switch.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
