# PAPER.md / REPORT.md 增补草稿（round5 + round6，本地未提交、未推送）

状态标记：`[已证]` = 有 Fraction 精确或解析证明 + 可复算脚本；`[数值]` = 仅数值/采样；`[未闭合]`。
本文件只是可并入草稿，`PAPER.md`、`REPORT.md` 本体未改；所有脚本在 `ideas/06/experiments/MilkGin/sequential-audit/close/round5|round6/` 下（未提交）。

## A. 建议替换 PAPER.md §4 第 91–101 行（平台、κ*）为下列条目

1. **平台区间定理 [已证]**：对 κ∈[3/2, 1+h*]（h=κ−1∈[1/2, h*]），`V_static(κ)=V_seq(κ)=c(2κ−3)`，`gap=0`。其中 `h*=0.6021479774529241…` 是 `2h³−h²−2/27=0` 的唯一实根（Δ=−8/9）。
   - 顺序侧：轨道先验 λ_h={(h,1/3,1/3) 三排列各 1/3} 上 6912 条纯顺序策略 / 186 个 gap 多项式全部非负（`close\round5\seq_platform_cont.py`、`close\round5\platform_end\check_platform_end.py`）；静态侧 960 条 / 83 个同样非负。
   - 上界 P2（恒选 MAJ）。
2. **平台终点 [已证]**：`κ_p = 1+h* = 1.602147977452924…`。依据：ψ 策略（同类对 `(i,i)` 三重均匀、`11→J_i` 其余→MAJ）的 sup 悔损 `Φ(r)=max(0,2M−1)+(1/3)Σ r_i²(1−2r_i)` 在 `D(1+h)` 上等于 `ψ(h)=2h−1+h²(1−2h)/3+2/81`（h∈[h*,1]，解析证明：`f(x)=x²(1−2x)≤1/27`、`g(x)=2x−1+f(x)/3` 增、约束求和 `M≤h`，等号在 `(h,1/3,1/3)`）；`h>h*` 时 `ψ(h)<2h−1`。故平台值不能越过 `1+h*`；κ_p=κ* 仍 [未闭合]（κ*≥1.6353>1.6021，κ_p<κ* 已由本轮严格夹逼确证）。
3. **ψ 窗口 [已证]**：对 κ∈[1+h*, 5/3]（h∈[h*, 2/3]），`F_s(κ):=V_static(κ)/c=ψ(h)`；依据：轨道先验上 960 条静态策略 `E_s−ψ≥0` 精确判定（`round5\window_static_ext.py` 到 h_q；`round6\static_window\check_static_window.py` 到 2/3），上界由 ψ 策略。
4. **gap=0 连续区间 [已证]**：κ∈[3/2, 1+h_q]，`h_q=(5+√105)/24=0.6352896152483166…`（36h²−15h−5=0 较大根）。在 [1+h*, h_q] 有 `F_q=F_s=cψ(h)`：顺序侧 6912 条策略 `E−ψ≥0` 精确判定于 `[602147/10^6, 7941/12500]`（`round5\window_seq_ext.py`），静态侧 960 条同（`round5\window_static_ext.py`）。
5. **h_q 机制 [已证]**：恰 6 条自适应纯顺序策略 `(c1,k20≠c1,c1,(MAJ,J_{k20},MAJ,J_{c1}))` 的轨道先验 gap 为 `G(h)=5/81+(5/27)h−(4/9)h²`；`h_q` 为其较大根。h≤h_q 时 λ_h 双认证 `L_s=L_q=cψ(h)`；h>h_q 时 λ_h 上 `L_q=c(ψ+G)<cψ=L_s`（只是一边诊断，不单独构成 gap>0 证书）。
6. **κ* 严格夹逼 [已证]**：`1+h_q ≤ κ* ≤ 1.636`（即 1.635289615248… ≤ κ* ≤ 1.636）。上界证书列表：
   | κ | L_s/c | U_q/c | margin/c | 盒数 | 脚本 |
   |---|---|---|---|---|---|
   | 1.64 | 0.26646202 | 0.26636115 | 1.009e-4 | 12312 | `round6\seq_upper\cert_gap3.py` |
   | 1.638 | 0.26324331 | 0.26320330 | 4.001e-5 | 36490 | 同上 |
   | 1.637 | 0.26163112 | 0.26161611 | 1.501e-5 | 73818 | 同上 |
   | 1.636 | 0.2600170540 | 0.2600170537 | 3.137e-10 | 118283 | `round6\kstar_struct\cert_close.py`（a=0, q=24/25 计划） |
7. **[数值] 局部标度**：gap/c ≈ 11.4·(κ−(1+h_q))²（1.6356–1.637）；线性项被第二类紧世界 (t,t,h) 代价抵消。
8. **静态 ψ 窗口右端**：`[已证]` κ=2 处显式对称混合计划（设计对均匀；`10→J_i, 01→J_j, 11→½J_i+½J_j, 00→(261/500)MAJ+(239/500)J_k`）有严格上界 `U/c=2261/3375=0.669926 < ψ(1)=56/81=0.691358`（margin/c=217/10125，3 盒；`round6\static_window\cert_witness.py`）⟹ 窗口右端 < 2；`[数值]` 真实交叉点 (1.675, 1.68)（切平面 LP+SLSQP）；`[未闭合]` 1.70/1.68 严格证书。
9. **一般 κ 静态对偶 [已证-点/数值-族]**：候选支撑 `3 排列 (h,t,t) 等权 (1−q)/3 + 对角 (q0,q0,q0) 权 q` 在 10 个有理 κ∈{1.65,1.68,1.70,1.72,1.75,1.78,1.80,1.85,1.90,2.00} 给出精确对偶下界证书（先验可行、960 策略 `E≥L`、存在取等策略；`round6\static_dual_analytic\check_dual_analytic.py`），值见 `dual_analytic.json`（1.65→0.282441，1.70→0.347815，1.75→0.388088，1.80→0.419691，2.00→0.478711）；绑定 KKT 系统与活动档位（纯轨道 1.65–1.68；档 I ≈1.70–1.78；档 II ≈1.80–2.00）见 `equations.json`。闭式 [未闭合]。

## B. 建议替换 PAPER.md §6 第 124–126 行（未闭合清单）

1. **κ* 更紧上界 / κ*=1+h_q**：已从 [1.60,1.65] 收到 **[1+h_q, 1.636]**；κ*=1+h_q 未证（只证单点 1.636；未给 (h_q,h_q+ε) 的解析计划族）。κ=1.6355 在 80k 盒内不闭合（数值 slack ≈4.6e-7）。
2. **平台公式连续区间**：已闭合为 [3/2, 1+h*]（端点精确）；静态 ψ 窗口 [1+h*, 5/3] 已证；κ_p=1+h*<κ* 已确证（不再写 κ_p=κ* 未证）。
3. **静态 LP 对偶一般 κ 支撑族**：10 个有理点的精确下界证书 + KKT 绑定系统已有；`t(κ),q0(κ),q(κ)` 闭式、`L=F_s` 对偶最优性（连续上界）、档位切换点 [未闭合]。
4. **静态 ψ 窗口真实右端**：`[已证]` < 2（κ=2 见证）；`[数值]` ∈(1.675,1.68)；严格证书 1.80/1.70/1.68 [未闭合]。

## C. 复算命令（新产物）

```powershell
$py = "python"; $env:OMP_NUM_THREADS=4
# R5（约 1–2 分钟）
cd ...\close\round5\platform_end;          & $py check_platform_end.py
cd ...\close\round5;                       & $py window_seq_ext.py; & $py window_static_ext.py
cd ...\close\round5\seq_gap;               & $py window_zero_gap.py; & $py cert_gap2.py
cd ...\close\round5;                       & $py static_dual_general_k.py
# R6（慢：cert_close ~23 min；cert_gap3 ~20 min）
cd ...\close\round6\kstar_struct;          & $py mechanism.py; & $py cert_close.py
cd ...\close\round6\seq_upper;             & $py cert_gap3.py
cd ...\close\round6\static_window;         & $py check_static_window.py
cd ...\close\round6\static_dual_analytic;  & $py check_dual_analytic.py
```

## D. 引用文件

- R5：`close\round5\RESULT.md`、`platform_end\`、`seq_gap\`、`window_seq_ext.py`、`window_static_ext.py`、`seq_platform_cont.py`、`static_dual_general_k.py`
- R6：`close\round6\RESULT.md`、`kstar_struct\`、`seq_upper\`、`static_window\`、`static_dual_analytic\`