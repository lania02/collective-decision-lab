# -*- coding: utf-8 -*-
"""候选族 {3 轨道 (h,t,t) 等权 (1-q)/3 + 对角 (q0,q0,q0) 权 q} 的期望悔损枚举（Fraction 精确）。
F 单位 = 悔损/c；h=κ−1。复用 certify_static 的输出概率/悔损向量口径。
"""
import os, sys, itertools
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(EXP, "static"))
import certify_static as cs  # noqa: E402

DESIGNS = cs.designs_all()


def make_worlds(h, t, q0):
    h, t, q0 = F(h), F(t), F(q0)
    return [
        [h, t, t],
        [t, h, t],
        [t, t, h],
        [q0, q0, q0],
    ]


def weights(q):
    q = F(q)
    return [((1 - q) / 3), ((1 - q) / 3), ((1 - q) / 3), q]


def evaluate(worlds, wts):
    """返回 (L_F_unit, active_list)；E 以 F 单位(=悔损/c)计。active: (design, rule, E)。"""
    regs = [cs.regret_vec(r) for r in worlds]
    # 换算到 F 单位：悔损/c = regret / (1/5) = 5*regret
    c = F(1, 5)
    best = None
    active = []
    for d in DESIGNS:
        n_out = 3 if d[0] == d[1] else 4
        Ps = [cs.out_probs(r, d) for r in worlds]
        for rule in itertools.product(range(4), repeat=n_out):
            ev = F(0)
            for w, r in enumerate(worlds):
                e = sum(Ps[w][o] * regs[w][rule[o]] for o in range(n_out))
                ev += wts[w] * e
            Lf = ev / c  # F 单位
            if best is None or Lf < best:
                best = Lf
                active = [(d, rule, Lf)]
            elif Lf == best:
                active.append((d, rule, Lf))
    return best, active


def eval_float(h, t, q0, q):
    worlds = make_worlds(h, t, q0)
    wts = weights(q)
    L, active = evaluate(worlds, wts)
    return float(L), [(d, tuple(rule), float(v)) for d, rule, v in active]


if __name__ == "__main__":
    # R5 复核点
    pts = [
        ("1.7", 0.7, "4/15", "11/120", 832 / 172849),
        ("1.75", 0.75, "37/120", "1/15", 25 / 556),
        ("1.8", 0.8, "17/60", "1/15", 16 / 213),
    ]
    for name, h, t, q0, qf in pts:
        L, active = eval_float(h, t, q0, qf)
        print(f"k={name}: L/c={L:.6f} active={len(active)}")
        for d, rule, v in active[:6]:
            print("    ", d, rule, f"{v:.6f}")
