# -*- coding: utf-8 -*-
"""R12 入口：逐 κ 复算严格证书 + 交叉点 KKT/下界对偶核验，逐行输出 PASS/OPEN，exit 0。

PASS = 三阶精确 Taylor 外包围 B&B 队列清空且 env_margin≥1e-9（STRICT/BORDERLINE）；
OPEN = 未闭合或余量 <1e-9。证明链全部 Fraction；数值 sup 仅候选集下界，不进判定。
vert_hi（可行顶点精确上界）为诊断列，不参与 PASS/OPEN 判定。
交叉点 h=2/3：等式见证/面驻点/活跃互补/下界对偶在 r12_kkt.py 精确核验；
上界由 r12_h23_exact.py 分离变量解析证明闭合（F_s(5/3)=25/81）；r12_upper.py 的非严格 B&B 仅保留为历史尝试。
r12_static_end_exact.py 进一步证明对每个 h∈(2/3,1] 存在 wp>0 使 sup<ψ，故静态 ψ 窗口右端精确为 5/3。
"""
import os, sys, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(EXP, "close", "round9", "static_window"))
import r12_common as C12
import cert_r12 as CR12
import r12_kkt as K12
import r12_h23_exact as H12
import r12_static_end_exact as E12


def main():
    t_start = time.time()
    n_pass = n_open = 0
    for k, wd, wp, label, note, cap in CR12.PLANS:
        t0 = time.time()
        rec = CR12.run_one(k, wd, wp, note, max_boxes=cap)
        psi = F(C12.psi_of(F(k) - 1))
        margin = None if rec["env_margin"] is None else F(rec["env_margin"])
        j = CR12.judge(float(margin) if margin is not None else -1, rec["ok"])
        ok_pass = rec["ok"] and j in ("STRICT", "BORDERLINE")
        if ok_pass:
            n_pass += 1
            vm = "None" if rec["vert_margin"] is None else f"{rec['vert_margin']:.2e}"
            print(f"PASS κ={k} wd={wd} wp={wp} U={rec['U_env']:.7f} ψ={float(psi):.7f} "
                  f"env_margin={rec['env_margin']:.2e} vert_margin={vm} "
                  f"nsplit={rec['nsplit']} nleaf={rec['nleaf']} [{j}] ({time.time()-t0:.1f}s)")
        else:
            n_open += 1
            mg = "None" if rec["env_margin"] is None else f"{rec['env_margin']:.2e}"
            vm = "None" if rec["vert_margin"] is None else f"{rec['vert_margin']:.2e}"
            print(f"OPEN κ={k} wd={wd} wp={wp} ok={rec['ok']} env_margin={mg} "
                  f"vert_margin={vm} nsplit={rec['nsplit']} [{j}] ({time.time()-t0:.1f}s)")

    # 交叉点 KKT / 下界对偶精确核验（快速，Fraction/sympy）
    print("\n--- 交叉点 h=2/3 (κ=5/3) KKT / 下界对偶 ---")
    D, P = K12.basis_polys()
    rows, tie, f_eq = K12.verify_equality_point(D, P)
    face = K12.face_stationary(D)
    dual = K12.lower_bound_dual()
    kkt3 = K12.third_kkt(D, P)

    checks = []
    checks.append(("等式见证 f=ψ", all(r["f_eq_psi"] for r in rows) and bool(tie)))
    checks.append(("面驻点 ∂f/∂t=0", face["stationary"]))
    checks.append(("活跃世界互补 fP−fD=0", all(r["fP_minus_fD"] == "0" for r in rows)))
    checks.append(("下界对偶 Ls_F=25/81", dual["meets_target"]))
    checks.append(("P3(2/3)≠0", kkt3["P3_at_2_3"] != "0"))
    checks.append(("P6(2/3)≠0", kkt3["P6_at_2_3"] != "0"))
    for name, ok in checks:
        print(f"  {'PASS' if ok else 'FAIL'} {name}")
    if not all(ok for _, ok in checks):
        print("KKT/对偶核验存在未通过项，详见 r12_kkt.json")
        sys.exit(1)

    print("\n--- h=2/3 对角计划全域上界解析证明（r12_h23_exact.py）---")
    h12_out, h12_checks = H12.verify()
    for item in h12_checks:
        print(f"  {'PASS' if item[1] else 'FAIL'} {item[0]}")
    if not h12_out["all_ok"]:
        print("h=2/3 上界解析证明存在未通过项")
        sys.exit(1)
    print("  合并：下界 F_s(5/3)≥25/81（精确对偶）+ 上界 sup≤25/81（解析） => F_s(5/3)=25/81")

    print("\n--- 静态 ψ 窗口右端精确 =5/3 解析证明（r12_static_end_exact.py）---")
    e12_out, e12_checks = E12.verify()
    for item in e12_checks:
        print(f"  {'PASS' if item[1] else 'FAIL'} {item[0]}")
    if not e12_out["all_ok"]:
        print("静态窗口右端精确证明存在未通过项")
        sys.exit(1)
    print("  右端 κ=5/3 精确；对 κ∈(5/3,2] 有 F_s(κ)<ψ(κ-1)")

    print(f"\n汇总: 证书 PASS={n_pass} OPEN={n_open}；KKT/对偶、h=2/3 上界与静态右端精确证明全部 PASS；"
          f"总耗时 {time.time()-t_start:.1f}s")
    sys.exit(0)


if __name__ == "__main__":
    main()
