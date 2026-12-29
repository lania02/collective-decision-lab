# [06] 有限真值审计与最优顺序决策：极小极大精确解、极小多项式与切换边界

| 字段 | 本次记录 |
|---|---|
| 方向、提交账号、实验短名 | 06（延伸自 06 无标签评委聚合） / MilkGin / sequential-audit |
| 类型和进度 | 理论推导 + 精确证书（R5–R20）。主结果均已严格闭合：静态/顺序值双侧界与极小多项式、平台区间 [3/2,1+h*] 与 ψ 窗口 [1+h*,1+h_q]、**κ*=1+h_q 闭合（主 c_proof=0.118510；ε0=1/32 时 0.109881；R18 审计 R12 路线 c 可行域缺口后用 80 段固定有理先验另证 ε0=1/28 局部 gap，最小精确余量 9.3625e-8）**、**静态 ψ 窗口精确为 [1+h*,5/3]（右端有理点 κ=5/3，h=2/3；F_s(5/3)=25/81，R12d 证明 κ∈(5/3,2] 严格 F_s<ψ）**、一般 κ 对偶连续段 **[1.70, 2.00]**（48 中心，R17 审计其口径）、**R16 过渡带 [5/3,1.70] 统一严格下界 F_s≥5543/18000**、**R17 整段单先验 `t=1/3` 在 [5/3,2.00] 一步给 F_s≥49/162≈0.302469（不使用 Krawczyk）**、**R19 切换点严格括号 κ_entry∈[1.6957,1.6958]、κ_switch,1∈[1.7587,1.7589]、混合核心段 [1.7589,1.7961] 的 30 叶逐盒证书、κ_switch,2∈[1.7961,1.7963]，并精确分解 960 策略为 89 类、混合活动集恒 18 条、942 条非活动策略全盒严格高于混合值**、V_seq(2) 的六变量 KKT 坐标 **全部在 K=Q(t*) 且次数均为 43**（R13 证 V*=R(t*)∈Q(t*)、deg(V*)=43、f(t*,V) 1+5 分解；R14 证 s*,xA*,m*,n*,λ* 全在 K 且各生成域相等）；R15 将六个 43 次极小多项式显式展开为本原整系数多项式，均满足 `m_y(P_y(t))≡0 mod Pt` 且 mod 163 不可约 |
| 关联任务 | 本地委托：把 06 方向延伸按 08 的完成度补齐（严格上下界、极小多项式、参数切换边界、顺序常数、对偶证书、驻点解析认证）；R5–R20 追加：平台连续区间、κ* 闭合、静态 ψ 窗口、一般 κ 对偶、V_seq 代数刻画（六坐标全 K 闭合与六个 43 次极小多项式显式展开）、ε0 先验窗、R16 过渡带、R17 整段单先验覆盖、R18 路线 c 可行域审计/ε0=1/28 分段固定先验、R19 切换点/活动集符号证书与 R20 旧 ivutil 修复/历史证书重认证 |
| 基线版本 | `d85f6fa914545693bbd8f466f274854cf4f79c13`（lania02 main） |
| builds_on | `ideas/06/experiments/MilkGin/unlabeled-judge-minimax`（PR #4，`d657549`）的有限真值审计问题；本篇研究「先审计若干位真值再决策」的两步游戏，静态 vs 顺序两类信息结构 |
| 工具与分工 | 豆包（superagent：并行子代理做精确证书/消元/切换边界/驻点区间认证，本机 Windows Python 3.12，numpy/scipy/sympy 1.14，OMP≤4）；MilkGin 定范围与验收 |

## 假设与判据

**模型（冻结，见 `MODEL.md`）**。三位二元评委，世界由类分歧概率表示：类 k 以概率 c 成为少数派（基准 c=1/5），其余两位评委准确率满足下限 a（基准 a=3/5）。世界 r=(r1,r2,r3)∈[0,1]^3。

- 准确率：acc_MAJ=1−c(r1+r2+r3)，acc_i=1−c+c(r_i−r_j−r_l)；动作集 {MAJ,J1,J2,J3}；悔损 R=max acc−acc_a。
- 等价 d 坐标：d_0=r1+r2+r3，d_i=1−r_i+r_j+r_l；R=c(d_a−min d)；可行域 D(a,c)={d_i≤κ}，κ=(1−a)/c（基准 2）；h=κ−1。分区：max r_i≤1/2 ⟹ MAJ 最优，否则 argmax=argmax r_i。
- **静态（static）**：先选类对（可随机化），看这两位对两道审计题的回答，再选动作。
- **顺序（sequential）**：选 k1 看 x1，再按 (k1,x1) 选 k2 看 x2，再选动作。
- 目标值 V_static、V_seq 是对世界取 sup、对策略取 inf 的极小极大悔损（占 acc 绝对值单位）；F=V/c 为 d 单位的标度化悔损；gap=F_s−F_q。

**判据**。任何数必须给出双向证书：下界 = 有限个有理世界 + 有理权（Fraction 精确枚举/反向归纳）；上界 = 有理策略 + 多项式 Bernstein/Taylor 分支定界（B&B）或驻点区间认证。gap≤1e-6 记「严格双边界」；代数数极小多项式须给出不可约性证明（mod p 不可约 ⇒ Q 上不可约）。**证伪判据**：若存在先验冲突策略或分点使 gap 严格为正，则否定「κ*=5/3、平台延至 1.64」的旧拟合（已被 R5–R7 推翻，见 §结果）。

## 方法与复算

环境：Python 3.12（numpy/scipy；sympy 仅因式分解/消元用）；OMP≤4 单进程；判定性证书只用标准库 + Fraction。所有脚本路径为相对实验根目录（`_ROOT`，由 `__file__` 推出），不含本机绝对路径。从本目录运行（完整清单与耗时见 `REPRODUCE.md`）：

```powershell
python static\certify_static.py        # 静态：证书复算（ALL PASS，约 3 s）
python seq\certify_seq.py              # 顺序：证书复算（ALL PASS，约 13 s）
python close\minpoly\verify_all.py     # V_static 极小多项式消元链重建（约 2 s）
python close\stat_cert\stat_cert.py    # 顺序策略驻点解析/区间认证 + 运行时全局根隔离（约 32 s）
python close\stat_cert3\stat_cert3.py  # 3 参族驻点解析/区间认证 + 运行时全局根隔离（约 35 s）
python close\switch2\platform_cert.py  # 顺序侧平台点 F=2κ−3 精确证书（9 个有理格点，已被 R5 连续定理覆盖）
python close\static_dual\static_dual.py # 静态对偶世界族 + 平台定理（[3/2,8/5]，已被 R5 扩展）
# R5–R9 关键入口
python close\round5\platform_end\check_platform_end.py  # R5 平台区间/终点/静态 ψ 窗口（4 行 PASS）
python close\round5\window_static_ext.py                # R5 静态 960 策略 gap'≥0 于 [LO,HI]
python close\round5\window_seq_ext.py                   # R5 顺序 6912 策略 gap'≥0（精确 min_on）
python close\round7\kstar_struct\check_local_kstar.py   # R7 κ*=1+h_q（27 项 ALL PASS）
python close\round7\static_dual_analytic\check_r7.py    # R7 18 点对偶证书 + KKT 残差
python close\round8\static_window\check_r8b.py          # R8 6 设计证书（1.674/1.675/1.68）
python close\round8\lead_check\indep_check_r8.py        # R8 独立复核（自写 Fraction 区间 B&B）
python close\round9\static_window\check_r9.py           # R9 静态窗口 6 点 STRICT（6 PASS / 0 OPEN）
python close\round9\static_window\validate_env.py       # 包络安全校验
python close\round9\static_dual_analytic\check_r9.py    # R9 对偶：5 PASS / 3 OPEN（--recompute）
python close\round9\kstar_struct\check_r9_tight.py      # R9 c_proof=0.118510（ALL PASS）
python close\round9\vseq_algebra\vseq_r9.py             # R9 V_seq 消元链（exit 0，~270 s）
python close\round9\vseq_algebra\check_r9.py            # R9 xA 48 因子复核（exit 0，~27 s）
```

**方法链**：

1. 静态最优值有二参闭式变分（策略：异类对均匀；10→J_i，01→J_j，11→½(J_i+J_j)，00→q_s·MAJ+(1−q_s)·J_k），最优 u*≈0.6065168391541685，q*≈0.0170569014670679（400 位，`hp_values.txt`），V_static≈0.09574323906。
2. 顺序最优策略由 165 维切平面 LP 得到并按 S3 对称化：根均匀；x1=1 复审同类，x1=0 另选一类；四个叶子上的 MAJ/J 权重为有理数（见 `seq\cert_seq.json`）。
3. 上界：有理策略 + Bernstein/Taylor B&B（`static\certify_static.py`、`seq\certify_seq.py`、`close\seq_ub2\*`、`close\round7–9\*`）；驻点侧用 Krawczyk 算子 + Hessian 负定做解析/区间认证。
4. 极小多项式：V_static 由闭式变分 resultant 消元（deg 40 → 17 → 9 次因子）证 9 次（mod 7/19 不可约）。V_seq(2)：KKT 6 元系统 → 消元得 t*、s* 的 43 次多项式（QQ 不可约 + mod p 见证）；R13 用 p-adic Hensel 构造 `R(t)` 并严格证 `V*=R(t*)∈Q(t*)`、`deg(V*)=43`，`f(t*,V)=(V−R)Q5`（Q5 不可约）；R14 再构造 `S(t), XA(t), M(t), N(t), Λ(t)`，证 `s*,xA*,m*,n*,λ*` 全在 `K=Q(t*)`、各坐标 43 次且生成域相等；R15 用精确结式展开六个 43 次极小多项式（`expand_minpolys.py`），`verify_minpolys.py` 验证精确消失与 mod 163 不可约。
5. 切换边界/参数：R5 证平台区间 [3/2,1+h*]、ψ 窗口 [1+h*,1+h_q] 与 κ* 下界；R6–R7 证 κ* 上界（ε0=1/100 内 gap_F≥(35/4374)Δ²）；R8–R9 把 c_proof 提到 0.028492→0.118510；R6–R9 用轨道先验与 6 设计混合定价静态 ψ 窗口。

## 结果与差异

| 量 | 值 | 单位 | 状态 |
|---|---|---|---|
| V_static | 0.09574323906 | acc | 严格双边界 [0.0957432356, 0.0957434]，gap 1.64e-7 |
| V_static 极小多项式 | 次数 9（本原整系数，`close/minpoly/minpoly_V.txt`） | — | 已证（mod 7/19 不可约） |
| V_seq | 0.08262262 | acc | 严格双边界 [0.08262261563, 0.08262339847]，gap 7.83e-7 |
| 顺序策略驻点认证 | 驻点盒上界 0.0826226916；Krawczyk 存在 + Hessian 负定唯一 | acc | 已证（`close/stat_cert`） |
| 3 参顺序族证书 | 驻点盒上界 0.0826226687；全局根隔离 4 根 | acc | 已证（`close/stat_cert3`）；参数空间未区间认证 |
| 顺序优势 V_static−V_seq | 1.3121 | 百分点 | 严格双边界 [1.31198, 1.31208] |
| κ≥2 静态/顺序常数 | 0.4787162·c / [0.4131131, 0.4131229]·c | acc | 已证（双侧证书） |
| κ≤3/2 | V_static=V_seq=0，gap=0 | — | 已证（命题 2） |
| κ∈[3/2,2] 恒选 MAJ 上界 | 2κ−3 | d 单位 | 已证（命题 3） |
| **平台区间（gap=0）** | **κ∈[3/2, 1+h*]，1+h*=1.602147977452924…** | d 单位 | **[已证]**（R5；h* 为 2h³−h²−2/27=0 唯一实根） |
| **ψ 窗口** | **κ∈[1+h*, 1+h_q]，h_q=(5+√105)/24=0.6352896152483166…；F_s=F_q=cψ(h)** | d 单位 | **[已证]**（R5） |
| **κ*** | **κ* = 1+h_q = 1.6352896152483166…** | — | **[已证]**（R5+R7+R8+R9） |
| **局部 gap 系数** | 主：Δ∈(0,1/100] ⟹ gap_F ≥ 0.118510·Δ²（c_proof=293601280/2477445507）；R10：ε0=1/32 时 c_proof≈0.109881；R18 更正 R12 路线 c 覆盖范围并用 80 段固定有理先验证 **ε0=1/28** 局部 gap>0（不依赖 F_s≥ψ，最小精确余量 9.3625e-8） | F 单位 | **[已证]**（R9/R10/R18） |
| **静态 ψ 窗口右端** | **精确右端 κ=5/3（h=2/3）；静态 ψ 窗口为 κ∈[1+h*,5/3]**：F_s≥cψ 于 [1+h*,5/3]；h=2/3 处 F_s=25/81；R12d 证 κ∈(5/3,2] 严格 F_s<ψ；R12c 显式 STRICT 证书（1.66683–1.6685）为冗余复核 | d 单位 | **[已证]**（R6+R12b+R12d）；无剩余代数交叉 |
| **h=2/3 交叉点（κ=5/3）** | **F_s(5/3)=25/81（F 单位）=5/81（acc 单位）**：对角纯支计划解析上界 \(f\le25/81\) + 3 世界均匀先验精确对偶下界 | d 单位 | **[已证]**（R12b，`r12_h23_exact.py`） |
| **一般 κ 静态对偶** | R12 连续段 **κ∈[1.70, 2.00]**：48 中心（I 21 + II 27），L0_min≈0.34521，L1_max≈0.47678<ψ（R17 审计：中心点 Krawczyk + 固定可行先验腔室检查 + 960 策略区间枚举；盒连续覆盖 [7/10,1]）；**R16 过渡带 κ∈[5/3,1.70]**：固定轨道先验 `t=3/10` 给 `F_s(h)≥5543/18000≈0.307944`；**R17 整段单先验 `t=1/3,q=0`**：在 κ∈[5/3,2.00] 一步给 `F_s(h)≥49/162≈0.302469`（不使用 Krawczyk）；双边 `49/162≤F_s(h)≤ψ(h)`（h>2/3 严格）；**R19**：κ_entry∈[1.6957,1.6958]、κ_switch,1∈[1.7587,1.7589]、混合核心段 [1.7589,1.7961] 30 叶逐盒 Krawczyk + 权重、κ_switch,2∈[1.7961,1.7963]；960 策略精确分 89 类，混合活动集恒 18 条，942 条非活动策略全盒严格高于混合值（最小下界 `147374420561/250000000000000≈0.000589497682244`） | d 单位 | **[已证]**（R12+R16+R17+R19）；R19 为逐盒局部证书，不声称跨盒全局唯一连续分支 |
| **V_seq(2) 代数** | t*, s*, V*, xA*, m*, n*, λ* 均为 43 次不可约代数数（QQ 不可约 + mod p 见证）；**V*=R(t*)∈Q(t*)，deg(V*)=43**（R13）+ **s*=S(t*), xA*=XA(t*), m*=M(t*), n*=N(t*), λ*=Λ(t*) 全在 K=Q(t*) 且各生成域相等**（R14）；`f(t*,V)=(V−R)Q5` 为 1+5 分解；R15 展开六个 43 次极小多项式为本原整系数多项式（`minpoly_{V,xA,s,m,n,lam}.{json,txt}`），满足 `m_y(P_y(t))≡0 mod Pt` 且 mod 163 不可约；V_acc=0.0826226658548702，V_F=0.4131133292743510；R11 的 `V∉Q(t*)`、`V∉Q(s*)`、`xA∉Q(t*)` 三条结论全部被反例推翻 | — | 六坐标成员/次数/显式极小多项式 **[已证]**（R13+R14+R15） |
| 1.64 / 1.636 顺序 gap 证书 | gap/c>0（历史版本，已被 κ* 定理取代） | — | 已证（`close/switch2/gap_cert.json`、`close/round6/seq_upper`） |

**与基线的差异**：基线（unlabeled-judge-minimax）研究无标签聚合的 minimax；本实验把「有限真值审计」做成两步决策游戏，给出静态与顺序两类信息结构的精确极小极大值、静态值的代数次数、参数 (a,c) 的切换边界与 κ* 的精确位置。两者共享同一套「有限世界混合下界 + 多项式上界证书」的工具链。

**证伪记录**：κ*=5/3 与「平台公式延至 1.64」的旧拟合被严格否定；进一步 R5–R7 证得平台终点 1+h*≈1.60215，κ*=1+h_q≈1.63529（1.60≤κ*≤1.65 的旧括号已被闭合）。

## 失败尝试与边界

- **粗网格 + SLSQP 会低估 sup**（曾把 sup 低估 ~0.03）：早期 κ 扫描的静态上界不可信，已废弃并改用 Bernstein/Taylor B&B 证书；数值结果仅作探针。
- **切平面 LP 的裁剪导致 resultant 偏差**：`minpoly_lll.py` 的 LLL 整数关系扫描把 9 次关系误判为 4 次伪关系（系数过大），改为精确消元路线。
- **静态 LP 对偶退化**：单世界下界为 0，必须手工做轨道混合。
- **对称族限制造成假交叉点**：R6/R7 报告的静态 ψ 窗口数值括号 (1.675,1.68) 是「3 对设计均匀 1/3 + 逐对相同 00 混合」参数化产物；R8–R9 的 960 纯策略 LP + kink 感知候选世界发现对角设计 (k,k) 支撑与设计权重混合更优，数值交叉下移到 ≈5/3，严格上界推到 1.669。
- **区间 Newton 不收缩**（N 半径 ≈1.0005–1.0023·X 半径）：改用 Krawczyk 算子；R8 的 Krawczyk 用浮点近似逆（只算点盒），R9 改用精确 Fraction 伴随阵/行列式求逆后才通过连续段。
- **静态 B&B 假象**：R7 旧 `worst` 口径把已剪枝盒界与 (1,1,1) 角点混入导致 1.0/c 假象（已修）；R8 的 1.68 对称族薄边距（2.9e-6）未闭合，改用 6 设计计划。
- **R9 静态 1.672 之前是 borderline**（R8 包络 margin 6.87e-9）：Taylor 中心展开 + 可行域顶点感知包络在 R9 闭合 1.672（margin 1.85e-6）。
- **R9 对偶 h=0.70**：cond≈78.4、q0 方向收缩 1.78，陷局部根（I 档其它中心 0.72–0.79 包含成立）；E−L 过渡段 0.75–0.79 非紧 slack 为负。
- **V_seq(2) 消元**：R8 t/s 43 次多项式候选 → R9 证不可约；R10–R12 的 `V∉Q(t*)`/`V∉Q(s*)` 判据因忽略特化降次而撤回；R13 用 Hensel 显式构造 `R(t)` 反驳并闭合 `V*=R(t*)∈Q(t*)`、`deg(V*)=43`；R14 构造 `S,XA,M,N,Λ` 并证六坐标全在 K 且次数均 43，同时推翻 `V∉Q(s*)`、`xA∉Q(t*)`；xA 48 次二元因子仅作历史记录。
- **未闭合**：(1) 静态 ψ 窗口已闭合：窗口精确 κ∈[1+h*,5/3]（h∈[h*,2/3]），F_s(5/3)=25/81（R12b 上界 + 精确对偶下界），κ∈(5/3,2] 严格 F_s<ψ（R12d，`r12_static_end_exact.py`）；R12c 的 1.66683–1.6685 STRICT 证书为冗余复核，不再有精确代数交叉缺口。(2) 一般 κ 对偶 R12 [1.70,2.00] 与 R16 [5/3,1.70] 连续覆盖 [5/3,2.00]，R17 单先验一步覆盖整段 [5/3,2.00]（`F_s≥49/162`）并审计 R12 口径；R19 已给切换点严格括号与混合核心段 30 叶证书，并完成 960 策略 89 类的精确符号分解（混合活动集恒 18 条、942 条非活动严格为正）；口径为逐盒局部证书，不声称跨盒全局唯一连续分支；共享旧 `ivutil.IV.__pow__` 偶次幂缺陷已由 R20 修复并完成 R8–R12 历史证书重认证（R12 `switch_r12.json` 14 条入口包含标记由 true 更正为 false，首包含点 1.7000/1.6975/1.6965；R12 OPEN 口径与 R19 证书不变）；`L≥cψ` 在 h>2/3 与 R12d 的 F_s<ψ 矛盾，已撤销。(3) V_seq(2) 六坐标的 43 次极小多项式已由 R15 显式展开并通过 `verify_minpolys.py` 独立复核（已闭合）。(4) ε0>1/28 局部 gap 与 ε0>1/32 主证明（受静态先验窗限制）；R12 路线 c 的整条带缺口已由 R18 审计更正并由分段先验证书修复到 1/28；ψ 级 F_s≥ψ 在 h>2/3 不可达（不是缺口）；D 下界未闭合。(5) 3 参顺序族参数空间 (mA,nB,w) 未区间认证；立方体外负根未隔离；静态 KKT 非活跃世界 fP−fD 符号包围未做（不影响值与窗口）。详见 `PAPER.md` §10。
- 不能推出的结论：不能由 κ=1.625 的数值正 gap 断言其严格性（现已被 κ* 定理覆盖）；不能由 mod p 不可约省掉 Gauss 引理的论证。

## 08 对齐交付面（2026-12-29 补齐）

按 `BENCHMARK_08.md` 的 12 项口径补齐交付面，本轮新增/明确：

- `PLAN.md`（范围与判据，写于 R5–R14 之后，非事前注册）、`REVIEW.md`（固定版本 `635d180` 的内部独立复核，非外部审稿）、`PAPER.pdf` 与 `Overview-zh.pdf`（由 `typeset.py` 将 `PAPER.md` / `CONCLUSION.md` 转 HTML 后经 Edge 无头打印）。
- `build_tex.py`：用 MiKTeX 25.12 的 `pdflatex` 两遍编译 `PAPER.tex`，生成 `PAPER-en.pdf`（0 warnings / 0 errors）；构建在隔离临时目录完成，不污染仓库。
- R15 极小多项式展开（`close/round13/vseq_algebra/`）：`expand_minpolys.py` 用精确结式生成 `minpoly_{V,xA,s,m,n,lam}.{json,txt}`（6 进程约 151 s）；`verify_minpolys.py` 验证六个 43 次本原多项式精确消失且 mod 163 不可约（约 42 s）；`check_r13.py` 扩为 **9/9 PASS（约 65 s）**。
- R16 过渡带轨道先验覆盖（`close/round16/orbit_cover/`）：`orbit_cover.py` 用固定有理先验 `t=3/10,q=0` 对 960 策略做精确区间枚举，证 `h∈[2/3,7/10]` 上 `F_s(h)≥5543/18000`；与 R12 合并覆盖 `[5/3,2.00]`。
- R17 整段单先验与 R12 口径审计（`close/round17/`）：`full_cover.py` 用固定先验 `(h,1/3,1/3)` 三排列各权 `1/3`、`q=0` 在 `h∈[2/3,1]`（κ∈[5/3,2]）一步给 `F_s(h)≥49/162≈0.302469`，不使用 Krawczyk；`audit_r12.py` 核对 R12 48 中心记录与盒连续覆盖 [7/10,1]，明确 Krawczyk 仅为中心点根认证，连续下界来自固定先验腔室检查 + 960 策略区间枚举。`check_r17.py` 2/2 PASS。
- R18 路线 c 审计与 ε0=1/28 分段固定先验（`close/round18/`）：`audit_r12_route_c.py` 确认 R12 P0 仅在 `h≥228/341` 可行，`h=2/3` 违反 `2/1023`；`piecewise_cover/` 用 80 段固定有理先验（每段 `(a,t,t)` 三排列各权 `1/3`、`t≤a`，960 策略精确枚举）覆盖 `[2/3,67101/100000]⊃[2/3,HHI28]`，最小精确余量 `9.3625e-8`。`check_r18.py` 2/2 PASS（约 3.4 s）。
- R19 切换点严格夹逼与混合活动集符号分解（`close/round19/`）：`dual_switch/r19_core.py` 实现本地安全 Fraction 区间与参数化 Krawczyk（修正旧 `ivutil.IV.__pow__` 偶次幂跨零缺陷）；`build_r19.py` 仅以 scipy 定位候选并生成 `r19_certificate.json`（843,481 bytes）；`verify_r19.py` 纯精确重算 `ok:true,n_fail:0`（约 39 s）。证书覆盖入口 `I_div`（含 q=0 面 Bernstein 负覆盖）、pair-I/switch-1、核心段 30 叶逐盒、switch-2/pair-II；精确展开 960 策略为 89 个多项式类，混合活动集恒 18 条（4 类），942 条非活动策略归为 85 个差多项式类并全盒严格为正（最小下界 `147374420561/250000000000000`）。`check_r19.py` 1/1 PASS（约 43 s）。
- R20 旧 `ivutil` 偶次幂缺陷修复与历史证书重认证（`close/round20/`、`close/round8/static_dual_analytic/ivutil.py`）：`IV.__pow__` 修补跨零偶次幂漏 0（`IV(-1,1)**2=[0,1]`），16 项精确单测通过；`check_r20.py` 1/1 PASS（约 49 s）。`check_r9/r10/r11/r12.py --recompute` 全部通过；R8 Krawczyk/cert_e 与 R11 50 条入口细盒零漂移；R12 `switch_r12.json` 147 条入口记录中 14 条旧 true 为假阳性已改 false、39 条仍真，首包含点更正为 1.7000/1.6975/1.6965；`r20_certificate.json` 存证。`reproduce.py` 扩为 11 组检查。
- `reproduce.py`：11 组检查一键复算；覆盖静态、顺序、V_static 极小多项式、R12 对偶连续段、R12 ε0 紧化、R13/R14/R15 域成员与极小多项式、R16 轨道先验下界、R17 整段单先验与 R12 审计、R18 分段先验与路线 c 审计、R19 切换点与混合活动集证书、R20 旧 ivutil 修复与 R8–R12 重认证。本机实测 **11/11 PASS，189.4 s**（R19 组 27.2 s，R20 组 48.1 s）。
- `review_bundle.py`：生成复核材料包（R18 时 761 文件 + `SHA256SUMS`，约 5.1 MB；R19 打包后更新文件数与大小）；空目录解包核对 SHA 并在包内跑通 `reproduce.py`。
- `LITERATURE.md` 更新至 v12（R5–R20），`forward.csv` 扩充 R20 主张映射（C20 闭合、C21 R12 更正）；`BENCHMARK_08.md` 同口径复算：首轮 68.54% → 补足 84.39% → TeX 编译 87.99% → R15 极小多项式展开 88.89% → R16 过渡带对偶 88.95%（R17/R18/R19/R20 主要以先验证书、分段先验证书、严格切换点证书、历史重认证与审计加固同一结论，评分口径暂不变）。
- 仍未对齐 08 的部分：无外部同行评审/第三方独立复算/形式化证明；无 08 式单/双栏多版式；`forward.csv` 只做内部主张映射，尚无 08 式系统检索范围记录；一般 κ 切换点等数学缺口保持不变。

## 交接

- **复核者优先查**：`static/cert_static.json`、`seq/cert_seq.json` 的 lower 世界/权（是否在 D 内、和是否为 1）与 upper 盒数；`close/stat_cert/stat_cert.py` 的 Krawczyk 包含与 Hessian 主子式；`close/round12/static_window/cert_r12_1670.json`（1.6670 STRICT，margin 1.6281e-7）、`cert_r12_16674.json`（1.6674 STRICT）、`cert_r12_16673.json`、`cert_r12_16672.json`、`cert_r12_tight.json`；`close/round12/static_window/r12_static_end_exact.py`（或 `r12_static_end_exact.json`，14 项 PASS）证明静态 ψ 窗口右端精确为 κ=5/3（h=2/3）；`close/round12/static_window/r12_h23_exact.py` 的 h=2/3 上界；`close/round12/static_dual_analytic/coverage_r12.json` 的 48 中心 [1.70,2.00] 与 `close/round17/audit_r12/audit_r12.py` 的 R17 口径审计；`close/round16/orbit_cover/orbit_cover.py` 与 `orbit_cover.json`（R16 过渡带下界 5543/18000）；`close/round17/full_cover/full_cover.py` 与 `full_cover.json`（R17 整段单先验下界 49/162）；`close/round18/audit_r12_route_c/audit_r12_route_c.json`（R12 路线 c P0 可行域缺口：`h=2/3` 违反 `2/1023`）与 `close/round18/piecewise_cover/{cover_segments.json,certificate.json}`（R18 80 段固定先验、ε0=1/28、最小余量 9.3625e-8）；`close/round19/dual_switch/{r19_certificate.json,verify_r19.py}`（R19 精确切换点括号、30 叶核心覆盖、89 类符号分解与 942 条非活动严格正性，最小下界 147374420561/250000000000000）；`close/round20/{check_r20.py,RESULT.md}`、`close/round20/ivutil_audit/{r20_core.py,recertify_r20.py,verify_r20.py,r20_certificate.json}`（R20 旧 ivutil 修复重认证与 R12 switch 14 条更正）；`close/round12/kstar_struct/check_r12_tight.json` 的路线 c 局部 gap（历史 floor=3/5 记录，R18 已更正范围）；`close/round13/vseq_algebra/check_r13.py`（R13+R14+R15 共 **9/9 PASS**，约 71 s）及 `verify_R.json`、`kkt_root_cert.json`、`R_identity_cert.json`、`q5_irreducible_cert.json`、`verify_S.json`、`S_identity_cert.json`、`verify_kkt_field.json`、`kkt_field_identify_cert.json`（六坐标全在 K 且次数 43）、`minpoly_{V,xA,s,m,n,lam}.{json,txt}` 与 `minpoly_verify.json`（六个 43 次极小多项式精确展开、本原、mod 163 不可约）。R11/R12 的 `V∉Q(t*)/Q(s*)/xA∉Q(t*)` 记录仅保留为历史，三条结论均已被 R13/R14 推翻。
- **下一项最有价值的检验**：局部 gap ε0>1/25（R18 已闭合 1/28，1/25 尚需新解析上界/更大参数族）；主证明 ε0>1/32 需静态先验窗突破；静态窗口右端已精确闭合为 5/3；V_seq(2) 六个 43 次极小多项式已由 R15 展开并复核；R19 已闭合一般 κ 切换点括号与混合段活动集符号分解（逐盒局部证书）；R20 已关闭旧 ivutil 历史证书重认证缺口。
- 目录：`static/`、`seq/`、`switch/`（早期）、`close/minpoly/`、`close/seq_ub2/`、`close/stat_cert/`、`close/stat_cert3/`、`close/switch2/`、`close/static_dual/`（至 PR #18 前）；**`close/round5/`–`close/round20/`（R5–R20 脚本、证书、RESULT.md，每轮顶层有汇总；R14 与 R13 同置 `round13/vseq_algebra/`，R16 在 `round16/orbit_cover/`，R17 在 `round17/`，R18 在 `round18/`，R19 在 `round19/dual_switch/`，R20 在 `round20/ivutil_audit/`）**；`PAPER.md`（主稿 v12）、`REPRODUCE.md`、`LITERATURE.md`、`MODEL.md`、`CONCLUSION.md`。
- 共享文件（首页、项目索引、书目）由整合者另行更新；仅 fork 分支 `06/MilkGin/sequential-audit`，PR #18 已更新至 R5–R20，等待维护者合并。