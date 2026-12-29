# -*- coding: utf-8 -*-
"""生成 cert_static.json：精确下界 + Bernstein B&B 定上界，落盘证书。

复算路径与 certify_static.py 一致；仅标准库 + Fraction。
"""
import os, sys, json, time
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import certify_static as CERT

# ---- 下界：有理近似连续对偶支撑 ----
P  = F(245927, 625000)         # p  ≈0.3934832
Q0 = F(170569, 10_000_000)     # q0 ≈0.0170569
T  = F(1161361,10_000_000)     # t  ≈0.1161361
LOWER_WORLDS = [[1, P, P], [P, 1, P], [P, P, 1], [Q0, Q0, Q0]]
w = (1 - T) / 3
LOWER_WEIGHTS = [w, w, w, T]

Q = F(13050821, 25_000_000)    # 00 分支 MAJ 权重 ≈0.52203284
U11 = F(1, 2)
TARGET = F(957434, 10_000_000)  # 0.0957434

RULES = {
    "0,1": [{0: Q, 3: 1-Q}, {2: 1}, {1: 1}, {1: F(1,2), 2: F(1,2)}],
    "0,2": [{0: Q, 2: 1-Q}, {3: 1}, {1: 1}, {1: F(1,2), 3: F(1,2)}],
    "1,2": [{0: Q, 1: 1-Q}, {3: 1}, {2: 1}, {2: F(1,2), 3: F(1,2)}],
}


def rules_str():
    return {k: [{str(a): str(p) for a, p in q.items()} for q in qs]
            for k, qs in RULES.items()}


def main():
    L, linfo = CERT.lower_bound_exact(
        [[CERT.F(x) for x in x] for x in LOWER_WORLDS],
        [CERT.F(x) for x in LOWER_WEIGHTS])
    print("L =", L, float(L), "design", linfo[0], "rule", linfo[1])

    polys = [CERT._e_poly(am, U11, Q) for am in range(4)]
    Ts = [CERT._to_tensor(p) for p in polys]
    t0 = time.time()
    ok, n_box, depth, ub = CERT._bern_certify(Ts, TARGET, max_boxes=200_000)
    print(f"Bernstein ok={ok} boxes={n_box} depth={depth} ub={ub}={float(ub):.8f} t={time.time()-t0:.1f}s")
    assert ok and ub is not None and ub <= TARGET

    cert = {
        "meta": {
            "model": "direction-06 static two-audit minimax",
            "c": "1/5", "floor": "3/5", "actions": CERT.ACTIONS,
            "reference_interval": "0.095742 - 0.095744 (collaborator, float)",
            "closed_form": "V = [g(q0) f(u) + u^2(1-2q0)(2q0-q0^2)] / [5(3g(q0)+u^2)], u=1-p, f(u)=u(4-u-2u^2), g(q)=(1-q)^2(1-2q); u*=0.606516845, q*=0.017056909",
            "policy": "均匀抽异类对 {i,j} (k 为第三类); 10->J_i, 01->J_j, 11->1/2 J_i+1/2 J_j, 00->q MAJ+(1-q)J_k, q=0.52203284",
        },
        "lower": {"type": "finite_world_bayesian_lower",
                  "worlds": [[str(x) for x in x] for x in LOWER_WORLDS],
                  "weights": [str(x) for x in LOWER_WEIGHTS], "value": str(L)},
        "upper": {"type": "static_bernstein_bnb",
                  "design_mu": {"0,1": "1/3", "0,2": "1/3", "1,2": "1/3"},
                  "rules": rules_str(), "q_00": str(Q), "u_11": str(U11),
                  "box_cap": 200_000, "value": str(TARGET), "achieved_ub": str(ub),
                  "bernstein": {"method": "per-axis degree-2 tensor Bernstein coefficient, adaptive subdivision",
                                "n_boxes": n_box, "depth": depth}},
    }
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cert_static.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(cert, f, ensure_ascii=False, indent=1)
    print("written", out)


if __name__ == "__main__":
    main()
