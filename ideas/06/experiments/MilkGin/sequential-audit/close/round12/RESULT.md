# R12 汇总：静态 ψ 窗口右端精确 =5/3（R12d）、对偶连续段 [1.70, 2.00]、V 代数（R13/R14 已修正为六坐标全 K、次数均 43）、ε0=1/30 固定先验

> **R18 更正（2026-12-29）**：本表“ε0=1/30 固定先验”行的原路线(c) 证明存在可行域口径缺口。旧 `local_gap_exact.feasible_world_exact` 只按 `floor=3/5` 的 `r_i−r_j−r_l≥−1` 检查，未按参数化 `D(h)` 检查；P0 实际要求 `h≥228/341`，在 `h=2/3` 违反 `2/1023`，原证书只覆盖 `[228/341,HHI30]`。R18 反例审计见 `close/round18/audit_r12_route_c/`；整条带覆盖已由 `close/round18/piecewise_cover/` 的 80 段固定有理先验修复，并把局部 gap 常数推进到 `ε0=1/28`（最小精确余量 `9.3625e-8`）。原 R12 其余结论（静态窗口、48 中心连续段、V 代数）不受影响。下文保留历史记录。

状态：R12 严格证书与探针，已随 R5–R18 并入 PR #18，等待维护者合并；主稿 `PAPER.md` 为 v10（含 R5–R18）。以下结果均在本机以 `OMP_NUM_THREADS=4` 实测；未删除任何 R5–R11 文件。**R13/R14 勘误**：V_seq(2) 原 `V∉Q(t*)`、`V∉Q(s*)`、`xA∉Q(t*)` 结论及证明均撤回并被反例推翻；R13 证 `V*=R(t*)∈Q(t*)`、`deg(V*)=43`；R14 证 `s*,xA*,m*,n*,λ*` 全在 `K=Q(t*)` 且次数均 43。

## 结论总表

| 方向 | R12 严格新结果 | 状态 | 入口（各子目录内） |
|---|---|---|---|
| 静态 ψ 窗口 | **R12d 解析定理：静态 ψ 窗口右端精确为 κ=5/3（h=2/3），窗口 = [1+h*,5/3]**；F_s=ψ 于 [1+h*,5/3]，F_s(5/3)=25/81（R12b 解析上界 + 精确对偶下界），且对每个 κ∈(5/3,2] 取充分小 wp>0 的 6 支撑对称混合计划有 sup_D<ψ（`r12_static_end_exact.py` 14 项 PASS，`r12_static_end_exact.json` all_ok）；R12c 显式 STRICT 证书（1.6674/1.6673/1.6672/1.6670/1.6675 及新增 1.6669/1.66685/1.66683）均为窗外冗余复核；1.6667（3000 叶）数学上 margin 3.629638e-10>0 但低于旧门限，记 ok=false；wp=1/297 的 2000 叶尝试负 margin 记 ok=false | **[已证]** `r12_static_end_exact.py` 14 PASS；`check_r12.py` 已接入 E12（此前实测 PASS 9 / OPEN 3，重跑待做）；独立最大堆证书作冗余复核 | `static_window/r12_static_end_exact.py`、`static_window/check_r12.py`、`static_window/r12_tighten_16674.py`、`static_window/r12_h23_exact.py` |
| 一般 κ 静态对偶 | **连续段 κ∈[1.70, 2.00] 闭合**：48 中心（I 21 + II 27）；R11 的 h=0.800 缺口由 4 个细中心（dh=0.000625）补上；三段 S1 [1.70,1.755] 6 紧策略、S2 [1.76,1.795] 18 紧策略、S3 [1.805,2.00] 12 紧策略，盒重叠；L0_min=0.34521（regret 下界 0.06904）；L1_max=0.47678<ψ，最薄 ψ−L0=0.01415；**L 未追上 ψ** | [已证] PASS 3 段 + L<ψ；κ_entry / κ_switch OPEN | `static_dual_analytic/check_r12.py` |
| κ_entry / κ_switch | κ_entry 数值括号 (1.6955, 1.6958)；面支 2×2 Krawczyk 包含成立于 1.6900/1.6930/1.6950/1.6955；q=0 面全局最优性/分支唯一性未认证。κ_switch：I→mixed (1.7588,1.7594)，mixed→II (1.7956,1.7963)；混合段活动集 18/9/6 摆动未做严格符号分解 | [未闭合] | 同上 |
| V_seq(2) 代数 | **R13/R14/R15 修正**：V*=R(t*)∈Q(t*)，deg(V*)=43，f(t*,V)=(V−R)Q5 为 1+5 分解；R14 证 `s*,xA*,m*,n*,λ*` 全在 `K=Q(t*)` 且各坐标次数 43、各生成域相等；R15 展开六个 43 次极小多项式并验证精确消失、mod 163 不可约（`close/round13/vseq_algebra/check_r13.py` **9/9 PASS**）；R10/R13：f 为 deg_t=39/deg_V=6；p=163 分支 \(T_p=\mathrm{Res}_t(P_t,K)\bmod 163\) 次数 258（SDF 43/172）。原 R11/R12 的 V∉Q(t*)、V∉Q(s*)、xA∉Q(t*) 结论全部被推翻 | 六坐标成员/次数/显式极小多项式 **[已证]**（R13+R14+R15） | `vseq_algebra/check_r12.py`（历史）；`../round13/vseq_algebra/check_r13.py` |
| ε0=1/30 固定先验 | **R12 原记录（整条带覆盖已由 R18 更正）**：固定先验 P0（`L_uv=829/3072`，`α̂=3/5`）只在真实可行区间 `[228/341,HHI30]` 给局部 gap>0（右端余量 9.934e-5）；原称覆盖 `[2/3,HHI30]` 因可行性谓词只查 floor=3/5 而有缺口（h=2/3 缺 2/1023）。R18 用分段固定先验修复并推进到 `ε0=1/28`（80 段）；ψ 级 `F_s≥ψ` 在 h>2/3 与 R12d 的 `F_s<ψ` 矛盾，已撤销为不可达目标 | 历史记录；整条带修复见 R18 | `kstar_struct/check_r12_tight.py`（历史40 PASS）；`close/round18/check_r18.py` |

## 与 R11 的净进展

1. **静态窗口右端**：先推进到 1.6670（全部 STRICT，显式复核点），随后 **R12d 解析证明右端精确为 κ=5/3（h=2/3）**：h∈[h*,2/3] 上 F_s=ψ（R5–R7+R12b，F_s(5/3)=25/81）；每个 h∈(2/3,1] 取充分小 wp>0 的 6 支撑对称混合计划有 sup_D<ψ（Δ 在唯一等号点 r*=(h,1/3,1/3) 为 (h−4/3)(h−2/3)(2h+1/3)<0 + 紧集连续性）。故不再有“精确代数交叉”缺口；R12c 的 1.6674/1.6673/1.6672/1.6670/1.6675 与新增 1.6669/1.66685/1.66683 STRICT 证书均仅作冗余复核。
   **R12b 新增**：h=2/3 上界由对角纯支计划的分离变量解析证明闭合（`r12_h23_exact.py`，12 项 PASS），与精确对偶下界合并得 **F_s(5/3)=25/81**，不再依赖非严格 B&B（`r12_upper.py` 的 4000 盒尝试仅作历史记录）。
2. **一般 κ 对偶**：44→**48 中心**，补上 h=0.800 与 [0.800,0.80375] 缺口，**连续覆盖 [1.70,2.00]**；但 κ_entry、κ_switch 仍在数值括号内，S2 18 紧策略活动集唯一性未证，L<ψ 未变。
   - **R16 后续**：过渡带 `[5/3,1.70]` 由单一有理轨道先验 `t=3/10,q=0` 给统一严格下界 `F_s≥5543/18000`，与 R12 合并覆盖 `[5/3,2.00]`；`h>2/3` 的 `L≥ψ` 因 R12d 的 `F_s<ψ` 已撤销，κ_entry/κ_switch 仅保留结构定位意义。
   - **R17 后续（口径审计 + 整段单先验）**：`close/round17/audit_r12/audit_r12.py` 确认 48 中心的连续下界来自固定可行先验 `x0` 的 `chamber_check`（盒内可行）+ `enumerate_E_centered` 960 策略区间枚举；旧 `rigid.krawczyk` 的残差只在中心 `h0` 取点，仅认证中心点（48 个精确有理数）处的 KKT 根，不声称对 `h∈h_iv` 逐 h 存在根。`close/round17/full_cover/full_cover.py` 另用单一有理先验 `t=1/3,q=0` 在整段 `h∈[2/3,1]` 一步给 `F_s≥49/162≈0.302469`（不使用 Krawczyk），与 R12 结论一致但更粗、证明链更短。
3. **V_seq(2)**：R12 的原 \(V\notin\mathbb{Q}(t^*)\)、\(V\notin\mathbb{Q}(s^*)\)、\(xA\notin\mathbb{Q}(t^*)\) 证明因特化降次逻辑错误撤回；R13 改为证成 `V*=R(t*)∈Q(t*)`、`deg(V*)=43`，且 `f(t*,V)=(V−R)Q5`（Q5 不可约）；R14 再证 `s*,xA*,m*,n*,λ*` 全在 `K=Q(t*)` 且次数均 43，三条非成员结论全部被推翻；R15 已展开六个 43 次极小多项式并验证精确消失与 mod 163 不可约（显式系数缺口闭合）。
4. **ε0**：固定先验下 1/30 的 L_uv-gap 局部差证成（min gap 9.934e-5）；但要用到 ψ 级 \(F_s\ge\psi\) 还差 1.881e-5，1/25 仍未检。

## 剩余缺口（按优先级）

1. **静态窗口**：已闭合。精确窗口 κ∈[1+h*,5/3]（h∈[h*,2/3]），右端有理点 κ=5/3；F_s(5/3)=25/81（R12b 解析上界 + 精确对偶下界）；κ∈(5/3,2] 严格 F_s<ψ（R12d `r12_static_end_exact.py`，14 项 PASS）；R12c 的 1.66683–1.6675 STRICT 证书为冗余显式复核；1.6667（3000 叶）精确 margin 3.629638e-10>0 但低于旧 1e-7 门限，`cert_r12_16667.json` 记 ok=false；`cert_r12_16667_w01.json` 记 wp=1/297 失败尝试（负 margin）。剩余仅静态 KKT 非活跃世界 fP−fD 符号包围（不影响值与窗口）。
2. **静态对偶**：κ_entry 左 q=0 面支严格认证；κ_switch 三段夹逼；混合段 18/9/6 活动集唯一性；L≥ψ / L 对 F_s 连续上界（目前 L1_max=0.47678，仍低于对应 ψ）。
3. **V_seq(2)**：R13+R14+R15 已闭合六坐标域成员、精确次数与六个 43 次极小多项式显式展开（`close/round13/vseq_algebra/`）；原 R11 的 `V*∉Q(s*)`、`xA*∉Q(t*)` 已被 R14 反例推翻，无需重证；xA 单变量化已由 `xA*=XA(t*)` 闭合；QQ 上 \(\mathrm{Res}_t(P_t,K)\) 仍视为爆炸。
4. **ε0**：ψ 级 \(F_s\ge\psi\) 在条带 [2/3,HHI] 仍缺，先验族 L/c 距 ψ 1.88e-5；1/25 的路线 c 未算；1/30 通过后若再上推，需新多世界先验族或全 D 连续先验 LP，天花板 \((11-\sqrt{105})/24\approx0.031377\)。

## 复算命令（实验根目录，`$env:OMP_NUM_THREADS=4`，python 3.12）

```powershell
python close\round12\static_window\check_r12.py            # 标准证书 PASS=9 / OPEN=3 + KKT/对偶 + h=2/3 解析上界 + R12d 右端精确（实测 167.9 s）
python close\round12\static_window\r12_static_end_exact.py # R12d 静态 ψ 窗口右端精确 =5/3（14 项 PASS，约 1 s）
python close\round12\static_window\r12_tighten.py         # 1.6675 STRICT（约 26 s）
python close\round12\static_window\r12_tighten_16674.py 3000 16670/10000 3160/9547 67/28641 cert_r12_1670.json  # 1.6670 STRICT（冗余复核）
python close\round12\static_window\r12_h23_exact.py       # R12b h=2/3 上界解析证明
python close\round12\static_window\r12_kkt.py             # KKT/对偶核验，写 r12_kkt.json
python close\round12\static_dual_analytic\check_r12.py
python close\round12\static_dual_analytic\check_r12.py --recompute
python close\round12\vseq_algebra\check_r12.py
python close\round12\kstar_struct\check_r12_tight.py
```

实测（本机，Python 3.12.10，`OMP_NUM_THREADS=4`）：`static_dual_analytic\check_r12.py` 回放 0.2 s exit 0；`r12_tighten.py` 26.2 s exit 0；`r12_tighten_16674.py` 1.6674 15.4 s / 1.6670 17.8 s exit 0；`kstar_struct\check_r12_tight.py` 34.1 s exit 0（40 PASS / 2 OPEN）；`vseq_algebra\check_r12.py` exit 0（28 PASS）；`static_window\check_r12.py` 167.9 s exit 0（9 PASS / 3 OPEN + KKT 6 PASS + h=2/3 12 PASS + R12d 14 PASS）；`r12_static_end_exact.py` 14 PASS exit 0。

## 文件

- `static_window/`：`cert_r12.json`、`cert_r12_tight.json`、`cert_r12_16674.json`、`cert_r12_16673.json`、`cert_r12_16672.json`、`cert_r12_1670.json`、`cert_r12_16669.json`、`cert_r12_166685.json`、`cert_r12_166683.json`、`cert_r12_16667.json`、`cert_r12_16667_w01.json`、`r12_tighten.py`、`r12_tighten_16674.py`、`r12_cut_dump.py`、`r12_h23_exact.py`、`r12_h23_exact.json`、`r12_static_end_exact.py`、`r12_static_end_exact.json`、`check_r12.py`、`RESULT.md`
- `static_dual_analytic/`：`coverage_r12.json`、`switch_r12.json`、`relation_r12.json`、`check_r12.py`、`RESULT.md`
- `vseq_algebra/`：`check_r12.py`、`r12_results.json`、`RESULT.md`
- `kstar_struct/`：`check_r12_tight.py`、`check_r12_tight.json`、`RESULT.md`