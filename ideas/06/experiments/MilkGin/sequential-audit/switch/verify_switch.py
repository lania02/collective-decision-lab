# verify_switch.py
# 方向 06 延伸：switch 条件的数值核对（float 网格 LP，非严格证书）。
# 复算三块：
#   (1) 松域 V ∝ c 定理：κ=(1-a)/c ≥ 2 时 V/c 与基准常数一致；
#   (2) gap=0 边界细扫（κ 坐标），区分 V=0 与平台 V≈c(2κ-3)；
#   (3) 退化域 κ≤1 时 D={0}、值为 0 的数值验证。
# 只读仓库、不 push。OMP 线程 4、单进程。
import os
os.environ.setdefault('OMP_NUM_THREADS', '4')
import sys, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from probe_lp2 import make_worlds, solve_seq
from probe_optimal_static import solve_static_optimal_design

STEP = 0.025


def run(a, c):
    R = make_worlds(STEP, floor=a, c=c)
    if len(R) == 0:
        return None
    vs, mu, rs = solve_static_optimal_design(R, c, 'global4')
    vq, rq = solve_seq(R, c, 'global4')
    return dict(a=a, c=c, kappa=(1 - a) / c, W=len(R),
                Vs=float(vs), Vq=float(vq), gap=float(vs - vq),
                fs=float(vs) / c, fq=float(vq) / c, fg=float(vs - vq) / c)


def heading(s):
    print('\n' + '=' * 8 + ' ' + s)


# ---------- (1) 松域 V ∝ c 核对 ----------
heading('(1) 松域核对：κ≥2（a ≤ 1−2c），比值应等于基准常数')
base = run(3 / 5, 1 / 5)
print(f"基准 a=0.60 c=0.20 κ=2.000  fs={base['fs']:.5f} fq={base['fq']:.5f} fg={base['fg']:.5f}")

loose = [(0.60, 0.15), (0.60, 0.10), (0.60, 0.05),
         (0.58, 0.20), (0.65, 0.10), (0.62, 0.15)]
loose_rows = []
for a, c in loose:
    r = run(a, c)
    loose_rows.append(r)
    print(f"a={a:.2f} c={c:.3f} κ={r['kappa']:.3f} W={r['W']:5d} "
          f"Vs/c={r['fs']:.5f} Vq/c={r['fq']:.5f} gap/c={r['fg']:.5f} "
          f"Δfs={r['fs']-base['fs']:+.2e} Δfq={r['fq']-base['fq']:+.2e}")

# ---------- (2) 边界细扫 ----------
heading('(2) 边界细扫：每档 c 扫 a，报告 κ 与 gap（平台 vs V=0）')
boundary = {
    0.10: np.arange(0.78, 0.89, 0.01),
    0.15: np.arange(0.66, 0.81, 0.01),
    0.20: np.arange(0.58, 0.73, 0.01),
    0.25: np.arange(0.53, 0.64, 0.01),
}
b_rows = []
for c, alist in boundary.items():
    last_pos = None
    first_zero = None
    for a in alist:
        if a > 1 - c + 1e-12:
            continue
        r = run(round(float(a), 4), c)
        if r is None:
            continue
        b_rows.append(r)
        tag = 'gap>0' if r['gap'] > 1e-5 else ('plateau' if r['Vs'] > 1e-5 else 'V=0')
        print(f"c={c:.3f} a={r['a']:.2f} κ={r['kappa']:.3f} W={r['W']:5d} "
              f"Vs={r['Vs']:.5f} Vq={r['Vq']:.5f} gap={r['gap']:.6f} [{tag}]")
        if r['gap'] > 1e-5 and last_pos is None:
            pass
        if r['gap'] > 1e-5:
            last_pos = r
        elif first_zero is None:
            first_zero = r
    if last_pos and first_zero:
        print(f"  -> 正数 gap 上界 κ={last_pos['kappa']:.3f}；首个零 gap κ={first_zero['kappa']:.3f} "
              f"（平台 Vs/c={first_zero['fs']:.3f}）")

# ---------- (3) 退化域 ----------
heading('(3) 退化域核对：κ≤1 时 D={0}，值应为 0')
for a, c in [(0.80, 0.20), (0.85, 0.10), (0.80, 0.15)]:
    r = run(a, c)
    print(f"a={a:.2f} c={c:.3f} κ={r['kappa']:.3f} W={r['W']:5d} "
          f"Vs={r['Vs']:.6f} Vq={r['Vq']:.6f} gap={r['gap']:.6f}")

# ---------- 平台边界世界分解 ----------
heading('(4) 平台边界世界 (x,y,y)：x=κ−1，R_1 分解核对')
for (x, y) in [(0.60, 0.35), (0.60, 0.325), (0.55, 0.30)]:
    d_maj = x + 2 * y
    d1 = 1 - x + 2 * y
    d2 = 1 + x
    d = [d_maj, d1, d2, d2]
    best = min(d)
    reg = [v - best for v in d]
    print(f"r=({x},{y},{y}) d=({d_maj:.3f},{d1:.3f},{d2:.3f},{d2:.3f}) "
          f"R_1(MAJ)={reg[0]:.3f} R_1(J1)={reg[1]:.3f} 2κ−3={2*(1+x)-3:.3f}")

out = dict(base=base, loose=loose_rows, boundary=b_rows)
with open(os.path.join(HERE, 'verify_switch.json'), 'w', encoding='utf-8') as f:
    json.dump(out, f, ensure_ascii=False, indent=1)
print('\nJSON ->', os.path.join(HERE, 'verify_switch.json'))
