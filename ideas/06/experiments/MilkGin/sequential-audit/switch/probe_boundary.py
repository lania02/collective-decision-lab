# probe_boundary.py
# 定位 gap=0 边界：固定 c，细扫 a；并复算松散域内 V/gap 对 c 的比例。
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from scan_switch import run_point, feasible

BOUNDARY = {
    0.10: [0.80, 0.82, 0.84, 0.86, 0.88],
    0.15: [0.68, 0.70, 0.72, 0.74, 0.76, 0.78, 0.80],
    0.20: [0.60, 0.62, 0.64, 0.66, 0.68, 0.70],
    0.25: [0.55, 0.57, 0.59, 0.60, 0.61, 0.62],
}

print("== 边界细扫（step=0.025） ==")
for c, alist in BOUNDARY.items():
    for a in alist:
        if not feasible(a, c):
            print(f"c={c:.3f} a={a:.2f} infeasible")
            continue
        r = run_point(a, c, 0.025)
        print(f"c={c:.3f} a={a:.2f} W={r['W']:5d} V_static={r['V_static']:.6f} "
              f"V_seq={r['V_seq']:.6f} gap={r['gap']:.6f}")

print("\n== 松散域比例检验（a=0.60，step=0.025） ==")
for c in [0.05, 0.10, 0.15, 0.20]:
    r = run_point(0.60, c, 0.025)
    print(f"c={c:.3f} V_s/c={r['V_static']/c:.5f} V_q/c={r['V_seq']/c:.5f} "
          f"gap/c={r['gap']/c:.5f}")
