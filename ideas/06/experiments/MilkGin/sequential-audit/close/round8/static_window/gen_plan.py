# -*- coding: utf-8 -*-
"""R8 #4：任意 6 设计凸组合的 per-chamber regret 多项式工厂（Fraction dict）。

推广 R7 polys.plan_poly：不再限定 3 对设计均匀 1/3；允许任意设计权重 μ 与每个
outcome 的动作分布 ν。设计类型：
  same(i) : 同 i 类抽样，outcome 00 / mid / 11
  pair(i,j): 异类抽样，outcome 00 / 01 / 10 / 11

口径不变：c=1/5；动作 0=MAJ,1=J1,2=J2,3=J3；R[a]=ACC[am]-ACC[a]。
本模块只生成/核验多项式；sup 上界证书仍由区间/Bernstein B&B 判定。
"""
import os, sys
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP)
import exact_static as es  # noqa: E402

X = [es.lin([0, 1, 0, 0]), es.lin([0, 0, 1, 0]), es.lin([0, 0, 0, 1])]
ONE = es.lin([1, 0, 0, 0])


def _one(i):
    return es.padd(ONE, es.pscale(X[i], -1))


def outcome_probs(kind, spec):
    """返回该设计各 outcome 的概率多项式列表（dict）。"""
    if kind == "same":
        i = spec
        q = X[i]
        om = _one(i)
        return [es.pmul(om, om), es.pscale(es.pmul(q, om), 2), es.pmul(q, q)]
    i, j = spec
    qi, qj = X[i], X[j]
    oi, oj = _one(i), _one(j)
    return [es.pmul(oi, oj), es.pmul(oi, qj), es.pmul(qi, oj), es.pmul(qi, qj)]


def build(am, designs):
    """chamber am 下的期望悔损多项式。

    designs: list of dict {
        "mu": Fraction 设计权重,
        "kind": "same" | "pair",
        "spec": i | (i,j),
        "weights": list[dict action->Fraction]  # 每个 outcome 一个动作分布
    }
    """
    R = es.regret_poly(am)
    total = {}
    for d in designs:
        mu = F(d["mu"])
        probs = outcome_probs(d["kind"], d["spec"])
        assert len(probs) == len(d["weights"])
        term = {}
        for po, w in zip(probs, d["weights"]):
            act = {}
            for ai, wt in w.items():
                act = es.padd(act, es.pscale(R[ai], F(wt)))
            term = es.padd(term, es.pmul(po, act))
        total = es.padd(total, es.pscale(term, mu))
    return total


def evaluate(poly, r):
    return es.peval(poly, [F(v) for v in r])


# ---- 直接 E_vec 参照（用于工厂自核验） ----------------------------------------
def evec_exact(designs, r):
    """任意设计分布下的精确期望悔损（acc 单位），返回 (值, argmax)。"""
    a = es.acc_lin  # noqa
    C = F(1, 5)
    # 直接用 ACC 线性式求当前世界各动作 acc
    acc = [es.peval(es.ACC[x], r) for x in range(4)]
    am = max(range(4), key=lambda t: acc[t])
    reg = [acc[am] - acc[t] for t in range(4)]
    tot = F(0)
    for d in designs:
        mu = F(d["mu"])
        probs = outcome_probs(d["kind"], d["spec"])
        for po, w in zip(probs, d["weights"]):
            p = es.peval(po, r)
            for ai, wt in w.items():
                tot += mu * p * F(wt) * reg[ai]
    return tot, am
