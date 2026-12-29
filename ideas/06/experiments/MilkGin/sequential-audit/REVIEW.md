# 06 有限真值审计：内部独立复核记录

**复核结论：R5–R14 的核心数值、极小多项式、切换窗口与 R13/R14 域成员结论在固定版本上通过程序复核；未发现反例。** 本复核是同一仓库内的独立脚本核对与风险排查，不是外部同行评审，也不是形式化证明。审查对象固定为提交 `635d18096968f40621188a6a2b41f656431ad433`；`PLAN.md`、`REVIEW.md`、`BENCHMARK_08.md` 等交付对齐文件写于其后，不改变本记录审查的数学版本。

## 一、审查对象与复算入口

- 复核对象：`PAPER.md` v7、`REPORT.md`、`REPRODUCE.md`、`close/round13/RESULT.md`、`close/round13/vseq_algebra/RESULT.md`，以及 `static/`、`seq/`、`close/minpoly/`、`close/round12/`、`close/round13/` 的脚本与 JSON 证书。
- 环境：Windows 本机，Python 3.12.10（sympy 1.14、numpy、scipy），`OMP_NUM_THREADS=4`；证书判定只用标准库 + `Fraction`，浮点只用于候选探测。
- 一键入口：`python reproduce.py`（本文件新增，执行下列 6 组检查并核对标记）；逐项命令与耗时见 `REPRODUCE.md`。
- 固定版本命令行实测输出（2026-12-29）：

| # | 检查脚本 | 实测输出摘要 | 判定 |
|---:|---|---|---|
| 1 | `static\certify_static.py`（3.5 s） | 下界 0.09574324，上界 0.09574340，gap 1.64e-7，B&B 749 盒/深度 29；`ALL PASS` | PASS |
| 2 | `seq\certify_seq.py`（13.9 s） | \(L=0.08262262\)，\(U=0.08262340\)，gap 7.83e-7；\(U_{\rm cube}=0.08262458\)，gap 1.96e-6；`ALL PASS` | PASS |
| 3 | `close\minpoly\verify_all.py`（1.8 s） | \(R_1=g_8g_9\)、\(T\) 次数 36 因子 (9,27)、\(m_V\mid T\)、mod 7/19 均 9 次不可约、content gcd 1 | PASS |
| 4 | `close\round12\static_dual_analytic\check_r12.py`（0.1 s 回放） | 连续段 \([1.70,2.00]\) 48 中心 PASS；\(L<\psi\) 全程（最薄 \(\psi-L_0=0.01415\)）；\(\kappa_{\rm entry}\)、\(\kappa_{\rm switch}\) 显式 OPEN | 部分 PASS（2 项明确未闭合） |
| 5 | `close\round12\kstar_struct\check_r12_tight.py`（23.6 s） | 40 项结构检查 PASS；\(\varepsilon_0=1/30,1/25\) 先验窗未覆盖的 2 项 OPEN；路线 c 固定先验局部 gap 证书 PASS，路线 a/b 仍 OPEN | PASS（附 OPEN） |
| 6 | `close\round13\vseq_algebra\check_r13.py`（20.9 s） | `verify_R`、`cert_kkt_root`、`cert_R_identify`、`cert_q5_irreducible`、`verify_S`、`cert_S_identify`、`verify_kkt_field`、`cert_kkt_field_identify` 八步全过；`R13/R14 check: 8/8 PASS` | PASS |

## 二、重点风险方向与反例检查

1. **否定结论是否被过度外推**：R11 曾记录 \(V^*\notin Q(t^*)\)、\(V^*\notin Q(s^*)\)、\(x_A^*\notin Q(t^*)\)。R13/R14 构造显式 Hensel 提升多项式 \(R,S,XA,M,N,\Lambda\in\mathbb Q[t]\)，并证六坐标同在 \(K=\mathbb Q(t^*)\)、次数均 43；三条旧结论已撤回。复核确认 `PAPER.md`、`REPORT.md`、`REPRODUCE.md`、本轮 `RESULT.md` 均同步写明撤回，未把历史 `check_r11.py` 输出当现行结论。
2. **“域成员”是否只靠数值判断**：`verify_R.py` 检查 \(f(t,R(t))\bmod P_t=0\)；`verify_S.py` 对比 30 位十进制；`cert_R_identify.py`/`cert_S_identify.py` 用 Fraction 区间证 \(f_V\) 与 \(dR_1'/ds\) 符号；`verify_kkt_field.py` 用 `kkt_field.json` 核六条 KKT 方程均零（`all_EQ_zero True`）。因此域成员与 KKT 相容性分别有独立程序证据；`cert_kkt_root.py` 给 Krawczyk 根盒（rad \(10^{-25}\)，盒宽 \(2.2\times10^{-40}\)）。
3. **1+5 分解是否真正不可约**：`cert_q5_irreducible.py` 在模 \((p=401,t=70)\) 验证 \(Q(70,V)\) 5 次因子不可约，配合 \(\deg(V^*)=43\) 与 \(f(t^*,V)=(V-R)Q_5\) 的域内分解，排除 \(Q_5\) 在 \(K\) 上继续分裂；不把“数值近似因式”当证明。
4. **证书上界是否覆盖整域**：静态上界来自有理策略 + 749 盒 Bernstein B&B（整立方体同值）；顺序上界来自有理策略 + 1035 盒 B&B，另有整立方体 913 盒上界作为无域剪枝对照。两份证书均用 `Fraction` 记录上下界与盒数，不依赖浮点优化器。
5. **切换窗口是否仍有代数交叉**：R12d 用 14 项符号恒等式证静态 \(\psi\) 窗口右端恰为 \(h=2/3\)（\(\kappa=5/3\)），且 \(h>2/3\) 时 \(F_s<\psi\)；R12b 用对角纯支计划全域上界 + 3 世界均匀对偶下界得 \(F_s(5/3)=25/81\)。R12c 的 1.66683–1.6685 STRICT 证书仅作冗余复核。
6. **参数空间盲点**：一般 \(\kappa\) 的 \(\kappa_{\rm entry}\) 数值括号 \((1.6955,1.6958)\) 与 \(\kappa_{\rm switch}\) I→II \((1.7588,1.7594)\)、mixed→II \((1.7956,1.7963)\) 均未严格夹逼；混合段活动集 18/9/6 未做严格符号分解；\(L\ge c\psi\) 未得。这些在 `PAPER.md` §10 与 `REPORT.md` 均标为 [未闭合]/[数值]，未冒充已证。
7. **\(\varepsilon_0\) 与先验窗**：主证明只给 \(\varepsilon_0=1/32\)；路线 c 固定先验原称给 \(1/30\) 局部 gap，R18 发现其可行性只查 floor=3/5，P0 实际只在 \(h\ge228/341\) 可行（\(h=2/3\) 缺 \(2/1023\)），已更正为 80 段固定先验并证明 \(\varepsilon_0=1/28\)（见文末 R18 补充）；\(\psi\) 级 \(F_s\ge\psi\) 不可能（R12d）。`check_r12_tight.py` 的 2 项 OPEN 与路线 a/b OPEN 仍如实保留。
8. **外推限制**：有限样本证书不能替代极限定理；`V_seq(2)` 的 43 次极小多项式目前是“成员/次数/范数形式”已证，显式系数未展开；三参族参数空间、立方体外负根、静态 KKT 非活跃世界符号包围均未认证。

## 三、复核工具与本记录的限制

- 复核脚本均为仓库内已提交代码；本次只重新运行并读其输出，不修改被审脚本的数学逻辑。`certify_static.py` 等脚本运行时会重写部分 JSON 的 `elapsed_s` 时间戳，数值字段未变。
- 本记录没有聘请外部审稿人、没有独立第三方复算、没有形式化证明（Lean/Coq）；因此“通过”仅表示固定版本上的内部证书链自洽，不能表述为外部认证。
- 复核后仍未闭合项已在 `PAPER.md` §10、`REPORT.md`「失败尝试与边界」和本文件第二节逐条列出；后续若声称闭合任一项目，须新增固定提交、严格证书与对应 `RESULT.md`，并更新本记录的审查版本。

## 四、固定版本之后的补充（2026-12-29）

本节不改变前三节对 `635d180` 的审查结论，只记录该版本之后的交付与证据更新：

- **TeX 编译**：安装 MiKTeX 25.12 后，`build_tex.py` 两遍编译 `PAPER.tex` 生成 `PAPER-en.pdf`（0 warnings）；中文 `PAPER.pdf` 仍由 `typeset.py` 生成，两类 PDF 在 `REPRODUCE.md` 明确区分。
- **R15 极小多项式展开**：`close/round13/vseq_algebra/expand_minpolys.py` 用精确结式把六个 43 次极小多项式展开为本原整系数多项式；`verify_minpolys.py` 独立验证 `m_y(P_y(t))≡0 mod Pt` 与 mod 163 不可约，**6/6 PASS（约 42 s）**；`check_r13.py` 更新为 **9/9 PASS（约 65 s）**。
- 因此第二节第 8 条“显式系数未展开”仅适用于固定版本 `635d180`，不再是当前状态；其余外推限制中除下文明确更正的项外保持不变。
- **R16 过渡带轨道先验下界**：`close/round16/orbit_cover/orbit_cover.py` 用固定有理先验 `t=3/10,q=0`（三世界 `(h,3/10,3/10)` 各权 `1/3`）对 960 个纯策略做精确 `Fraction` 区间枚举，得 `h∈[2/3,7/10]`（`κ∈[5/3,1.70]`）统一严格下界 `F_s(h)≥5543/18000≈0.307944`；与 R12 连续段合并覆盖 `[5/3,2.00]`；`h=2/3` 处精确值仍为 `25/81`。R12/R16 结果不依赖 `κ_entry/κ_switch` 的定位；本轮 `reproduce.py` 已由 6 组扩为 7 组，本机与空目录包内均 **7/7 PASS**（129.8 s / 134.8 s）。
- **R12d 对“ψ级 F_s≥ψ”的更正**：R12d 已证 `h>2/3` 时 `F_s(h)<ψ(h)`，故 HHI（`h≈0.6686`）处 `F_s≥ψ` 不可能；原 `1.88e-5` 差是合法下界与严格上界之间的正常间隙，不是待证缺口。第二节第 6、7 条中相关措辞应按此理解：`κ_entry/κ_switch` 仍为结构描述缺口，`L≥cψ` 已撤销；其余外推限制（外部审稿、形式化证明、参数空间、立方体外负根、inactive-world 符号包围）保持不变。
- **R17 整段单先验与 R12 Krawczyk 口径审计**：`close/round17/full_cover/full_cover.py` 取固定先验三世界 `(h,1/3,1/3)` 三排列各权 `1/3`、`q=0`，对 960 个纯策略在 `h∈[2/3,1]`（κ∈[5/3,2]）精确 `Fraction` 区间枚举得 `L0=49/162≈0.302469>0`；一步覆盖整段，不使用 Krawczyk，紧策略为 `(0,0)/(0,0,1)` 等三个对称项。`close/round17/audit_r12/audit_r12.py` 核对 R12 的 48 中心（I 21 + II 27）`chamber/lb_ok/slack_ok/preservation/inclusion` 全 True、闭盒并集连续覆盖 `[279/400,201/200]`（含 `[7/10,1]`），并确认旧 `rigid.krawczyk` 的残差仅在中心 `h0` 取点、`Jiv` 为保守包络，因此它只认证各精确有理中心点处的 KKT 根；连续下界由每个中心固定可行先验 `x0` 的 `chamber_check` + `enumerate_E_centered` 960 策略区间枚举给出，并非参数化 Krawczyk 的逐 `h` 根存在性。R12 连续覆盖结论保留，仅更正措辞；`reproduce.py` 已由 7 组扩为 8 组，本机实测 **8/8 PASS（约 141 s）**。
- **R18 路线 c 可行域审计与 ε0=1/28 分段固定先验**：`close/round18/audit_r12_route_c/audit_r12_route_c.py` 用精确 Fraction 复算 R12 路线 c P0：所需最小 `h_req=WH=228/341`，在 `h=2/3` 处违反 `2/1023`；旧证书仅覆盖 `[228/341,HHI30]`，原整条带 `[2/3,HHI30]` 结论按原文不成立（旧 `feasible` 字段只检查 floor=3/5 的 `r_i−r_j−r_l≥−1`）。`close/round18/piecewise_cover/` 将 `[2/3,HHI28]` 分成 80 个闭区间，每段取固定有理先验 `(a,t,t)` 三排列各权 `1/3`（`t≤a` 保证整段在 `D(h)` 内），用 `lower_bound_exact` 对 960 策略精确枚举并核对精确有理余量 `L/c−q_upper(b)>0`；最小余量 `9.3625e-8>0`。`q` 单调性与顺序侧 B&B 常数适用条件均用 `Q(√105)` 有理夹逼精确验证。`check_r18.py` **2/2 PASS（约 3.4 s）**；`reproduce.py` 由 8 组扩为 9 组。R12 原文件保留并加注更正，`check_r12_tight.py` 路线 c 标签改为历史记录。
- **R19 切换点严格夹逼与混合活动集符号分解**：`close/round19/dual_switch/` 使用本地安全 Fraction 区间（`IV.__pow__` 正确覆盖偶次幂跨零）与真参数化 Krawczyk，只读 `r19_certificate.json` 的 `verify_r19.py` 精确重算通过（`ok:true,n_fail:0`，约 39 s；`check_r19.py` 约 42.5 s）。结论：`κ_entry∈[1.6957,1.6958]`（`I_div` 分支，含 `q=0` 面 Bernstein 负控制系数覆盖）、`κ_switch,1∈[1.7587,1.7589]`、混合核心段 `κ∈[1.7589,1.7961]` 的 30 个叶盒逐盒 `mixed3` Krawczyk 与 `0<β<1, 0<α+β<1`、`κ_switch,2∈[1.7961,1.7963]`。精确展开 960 策略为 89 个多项式类：混合紧策略 4 类共 18 条，满足 `P0+P2=P1+P3`、`X=P1−P0`、`Y=P2−P0`、`P3=P0+Y−X`；其余 942 条按 `P0` 差多项式去重为 85 类，在全局盒内分别以 `P0`（53 类）或 `P2`（32 类）为参考严格为正，最小下界 `147374420561/250000000000000≈0.0005895`。据此 R12 `switch_r12.json` 的 `18/9/6` 活动数更正为浮点产物；精确分类下混合阶段恒 18 条活动策略。口径限制：各盒为局部根存在/端点括号，不声称跨盒全局唯一连续分支或盒外无根。R19 还把 `reproduce.py` 扩为 10 组。
- **R19 附带的区间库审计发现（已由 R20 闭合）**：共享 `close/round8/static_dual_analytic/ivutil.py` 的 `IV.__pow__` 对跨零偶次幂错误地取 `[min(lo^n,hi^n), max(...)]`，漏掉 0（`IV(-1,1)**2=[1,1]`，应为 `[0,1]`；`IV(-2,1)**2=[1,4]`，应为 `[0,4]`）。R19 不使用旧 `ivutil`；旧库可能影响 R9–R12 经 `ivutil` 的历史重算，需后续单独修复并复核。R18/R16/R17 的精确点枚举与 R19 证书不受该缺陷影响。
- **R20 旧 `ivutil` 修复与 R8–R12 历史证书重认证**：`IV.__pow__` 现对跨零偶次幂追加 0 并取 min/max，16 项精确单测通过（含 `iev((x−1)^2,[−1,3])=[0,4]`）。修复后 `check_r9/r10/r11/r12.py --recompute` 全部通过；确定性重验：R8 的 7 个 Krawczyk 点（含 4 个区间包含）与 7 行 `cert_e` 不变，R9 29 行覆盖记录零布尔/精确 `L0` 差异（仅浮点诊断 `min_slack` 因优化器末位差 3.0e-9），R10 4 个仅下界中心仍 `ok`，R11 `switch_r11.json` 50 条入口细盒零漂移。R12 `switch_r12.json` 147 条入口细盒中 **14 条旧 `inclusion=true` 为偶次幂漏 0 造成的假阳性，已改 `false`**，其余 39 条仍真；`entry_bracket` 更正为 `kkt_inc_first=1.7000`（原 1.6998）、`kkt_fine_inc_first=1.6975`（原 1.6973）、`kkt_vfine_inc_first=1.6965`（原 1.6965，true 数由 23 降为 12）。R12 的 OPEN 口径与 R19 严格切换点证书不受影响。`check_r20.py` 约 49 s PASS，`reproduce.py` 扩为 11 组；证详见 `close/round20/RESULT.md` 与 `r20_certificate.json`。

喵