# scan_switch.py
# 方向 06 延伸：把模型推广到 (a, c) 两个参数，扫描「顺序相对静态何时严格占优」。
#   a = 各评委准确率下限（floor，原 3/5）；
#   c = 每个分歧类概率（原 1/5），三类共 3c，一致类 1-3c。
# 口径：MODEL.md；LP 结构复用上层目录 probe_lp2.py / probe_optimal_static.py（float 网格 LP，非严格证书）。
# 只读 E:\mine，不 push、不改仓库。
import os, sys, csv, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from probe_lp2 import make_worlds, solve_seq
from probe_optimal_static import solve_static_optimal_design

# ---- 参数网格 ----
A_GRID = [0.58, 0.60, 0.62, 0.65, 0.70, 0.75, 0.80]
C_GRID = [0.05, 0.10, 0.15, 0.20, 0.25, 1.0 / 3.0]

STEP_COARSE = 0.05
STEP_FINE = 0.025


def feasible(a, c):
    """可行域非空判定：max_r min_i acc_i(r) = 1-c（在 r=0 取到），故 a <= 1-c。"""
    return a <= 1.0 - c + 1e-12


def run_point(a, c, step):
    R = make_worlds(step, floor=a, c=c)
    W = len(R)
    if W == 0:
        return None
    vs, mu, res_s = solve_static_optimal_design(R, c, 'global4')
    vq, res_q = solve_seq(R, c, 'global4')
    if not (res_s.success and res_q.success):
        return dict(a=a, c=c, V_static=np.nan, V_seq=np.nan, gap=np.nan,
                    W=W, step=step, mu=None,
                    note=f'LP fail: static={res_s.message}, seq={res_q.message}')
    return dict(a=a, c=c, V_static=float(vs), V_seq=float(vq),
                gap=float(vs - vq), W=W, step=step,
                mu=None if mu is None else [float(x) for x in mu], note='')


def main():
    rows = []
    # 粗扫
    for c in C_GRID:
        for a in A_GRID:
            if not feasible(a, c):
                rows.append(dict(a=a, c=c, V_static=None, V_seq=None, gap=None,
                                 W=0, step=None, mu=None,
                                 note='infeasible: a > 1-c'))
                continue
            r = run_point(a, c, STEP_COARSE)
            rows.append(r if r else dict(a=a, c=c, V_static=None, V_seq=None,
                                         gap=None, W=0, step=None, mu=None,
                                         note='empty domain'))
            print(f"coarse a={a:.2f} c={c:.4f} W={rows[-1]['W']:5d} "
                  f"V_static={rows[-1]['V_static']} V_seq={rows[-1]['V_seq']} "
                  f"gap={rows[-1]['gap']}")

    # 加密：基准点 + 粗扫 gap 偏小（接近 0）的点 + 两个 c 极端档
    refine = {(0.60, 0.20)}
    for r in rows:
        if r['gap'] is not None and not np.isnan(r['gap']) and r['gap'] < 0.005:
            refine.add((r['a'], r['c']))
    for c in (C_GRID[0], C_GRID[-1]):
        for a in A_GRID:
            if feasible(a, c):
                refine.add((a, c))

    for key in sorted(refine):
        a, c = key
        r = run_point(a, c, STEP_FINE)
        if r is None:
            continue
        # 用细网格结果覆盖对应粗扫行
        for i, old in enumerate(rows):
            if abs(old['a'] - a) < 1e-12 and abs(old['c'] - c) < 1e-12:
                rows[i] = r
                break
        print(f"fine   a={a:.2f} c={c:.4f} W={r['W']:5d} "
              f"V_static={r['V_static']:.6f} V_seq={r['V_seq']:.6f} "
              f"gap={r['gap']:.6f}")

    # ---- 写 CSV ----
    csv_path = os.path.join(HERE, 'scan.csv')
    with open(csv_path, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['a', 'c', 'V_static', 'V_seq', 'gap', 'step', 'W', 'note'])
        for r in rows:
            def fmt(x):
                return '' if x is None or (isinstance(x, float) and np.isnan(x)) else f'{x:.8f}'
            w.writerow([f"{r['a']:.2f}", f"{r['c']:.6f}", fmt(r['V_static']),
                        fmt(r['V_seq']), fmt(r['gap']),
                        '' if r['step'] is None else r['step'], r['W'], r['note']])

    json_path = os.path.join(HERE, 'scan.json')
    with open(json_path, 'w', encoding='utf-8') as f:
        json.dump(rows, f, ensure_ascii=False, indent=1)

    print(f"\nCSV -> {csv_path}\nJSON -> {json_path}")


if __name__ == '__main__':
    main()
