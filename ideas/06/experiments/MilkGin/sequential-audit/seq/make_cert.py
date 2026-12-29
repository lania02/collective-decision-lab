# -*- coding: utf-8 -*-
"""生成 cert_seq.json：下界取自切平面对偶有理化（lower_cand2.json）；
上界 Bernstein 三次多项式 B&B，分别在可行域 D 与整立方体 [0,1]^3 上核验。"""
import os, sys, json, time
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import certify_seq as CERT
import seq_poly as sp
import seq_ub as ub

lower_cand = json.load(open(os.path.join(HERE, "lower_cand2.json"), encoding="utf-8"))
M = F(369, 10000)      # L2 (x1=1,self,x2=0) MAJ 权重
N = F(59815, 100000)   # L4 (x1=0,other,x2=0) MAJ 权重
TARGET_D = F(826234, 10000000)      # D 上界目标
TARGET_CUBE = F(826246, 10000000)   # 整立方体上界目标


def certify(strategy, target, cube=False):
    polys = [sp.E_poly(a, M, N) for a in range(4)]
    Ts = [ub.to_tensor(p) for p in polys]
    if cube:
        ub.feasible_box = lambda a, b: True
    t0 = time.time()
    ok, cnt, dep, worst = ub.certify(Ts, target, max_boxes=200000)
    dt = time.time() - t0
    assert ok, "B&B 未闭合"
    print(f"  cube={cube} target={float(target):.9f} worst={worst}={float(worst):.9f} boxes={cnt} t={dt:.1f}s")
    return worst, cnt, dep


def main():
    L, _, _ = CERT.backward_induction(
        [[CERT.P(x) for x in w] for w in lower_cand["worlds"]],
        [CERT.P(x) for x in lower_cand["weights"]])
    print("L =", L, float(L))
    assert str(L) == lower_cand["value"]

    U, nD, depD = certify(None, TARGET_D, cube=False)
    Uc, nC, depC = certify(None, TARGET_CUBE, cube=True)

    strategy = {
        "root": ["1/3", "1/3", "1/3"],
        "after_x1": {"1": "re-audit same class", "0": "audit one of the other two classes uniformly"},
        "l2_maj_weight": str(M),
        "l4_maj_weight": str(N),
        "leaves": {
            "S1_x1=1_same_x2=1": {"action": "J_i"},
            "S2_x1=1_same_x2=0": {"mix": {"MAJ": str(M), "J_j": str((1-M)/2), "J_l": str((1-M)/2)}},
            "S3_x1=0_other_x2=1": {"action": "J_c2"},
            "S4_x1=0_other_x2=0": {"mix": {"MAJ": str(N), "J_third": str(1-N)}},
        },
    }
    cert = {
        "meta": {
            "model": "direction-06 sequential audit; c=1/5, floor=3/5",
            "actions": CERT.ACT,
            "domain": "D = { r in [0,1]^3 : acc_i >= 3/5 }",
        },
        "lower": {
            "type": "finite_world_bayesian_lower",
            "worlds": lower_cand["worlds"],
            "weights": lower_cand["weights"],
            "value": str(L),
        },
        "upper": {
            "type": "sequential_berstein_polynomial_bnb",
            "strategy": strategy,
            "value": str(U),
            "bnb": {"method": "degree-3 Bernstein coefficient adaptive subdivision (domain D)",
                    "n_boxes": nD, "depth": depD},
        },
        "upper_cube": {
            "type": "sequential_berstein_polynomial_bnb",
            "strategy": strategy,
            "value": str(Uc),
            "bnb": {"method": "degree-3 Bernstein coefficient adaptive subdivision (full cube [0,1]^3, no domain pruning)",
                    "n_boxes": nC, "depth": depC},
        },
    }
    out = os.path.join(HERE, "cert_seq.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(cert, f, ensure_ascii=False, indent=1)
    print("written", out)


if __name__ == "__main__":
    main()
