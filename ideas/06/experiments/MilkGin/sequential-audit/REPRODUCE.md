# REPRODUCE — 方向 06「有限真值审计与最优顺序决策」复现说明

所有命令在**本实验根目录**（仓库内 `ideas/06/experiments/MilkGin/sequential-audit/`）下运行。
脚本的路径都用 `__file__` 推出实验根（`_ROOT`），不含本机绝对路径。

```powershell
$env:OMP_NUM_THREADS=4
python 脚本路径   # Windows 下直接 python，无网络依赖
```

## 0 环境

| 依赖 | 版本 | 用在 |
|---|---|---|
| Python | 3.12.x | 全部 |
| 标准库 + `fractions.Fraction` | — | 所有**严格证书**脚本（不需要任何第三方包） |
| numpy / scipy | 运行环境实测可用 | 数值探针与 B&B 的运行代码（`gap_cert.py`、`probe_numerics.py`、`cutplane_*.py`） |
| sympy | 1.14.0 | 仅 `close/minpoly/verify_all.py`（与 `step8_factor_r1.py`）的 QQ 因式分解 |

## 1 严格复核（一条龙，应全部 ALL PASS）

| # | 命令 | 证明什么 | 依赖 | 耗时 | 期望输出（末行） | 落盘 |
|---|---|---|---|---|---|---|
| 1 | `python static\certify_static.py` | V_static∈[0.0957432356, 0.0957434]（下界 4 有理世界 + 上界 Bernstein 749 盒） | 标准库 | ~3 s | `ALL PASS: static certificate verified.` | 读 `static\cert_static.json` |
| 2 | `python seq\certify_seq.py` | V_seq∈[0.08262261563, 0.08262339847]，U_cube；L 对偶世界 | 标准库 | ~13 s | `ALL PASS in 12.9s` | 读 `seq\cert_seq.json` |
| 3 | `python close\minpoly\verify_all.py` | V_static 极小多项式 9 次：消元链重建、`m_V | T`、mod 7/19 不可约 | sympy 1.14 | ~2 s | 逐项 `True`，退出码 0 | 读 `close\minpoly\minpoly_V.json` |
| 4 | `python close\stat_cert\stat_cert.py` | 顺序策略驻点盒：Krawczyk 存在 + Hessian 负定唯一 + 盒内上界 0.0826226916 | 标准库 | ~13 s | `written stat_cert.json` | 写 `close\stat_cert\stat_cert.json` |
| 4b | `python close\stat_cert3\stat_cert3.py` | 3 参族驻点盒：Krawczyk 存在 + Hessian 负定唯一 + 盒内上界 0.0826226687 + 全局根隔离 4 根 | 标准库 | ~35 s | `written stat_cert3.json` | 写 `close\stat_cert3\stat_cert3.json` |
| 5 | `python close\switch2\platform_cert.py` | 平台点 F_s=F_q=2κ−3（顺序侧 9 个有理格点 κ=3/2+q/80，q=0..8，t=1/3） | 标准库 | ~1 s | `platform_cert.json written` | 写 `close\switch2\platform_cert.json` |
| 5b | `python close\switch2\platform_fine.py` | 更细格点扫描与相等轨迹（`platform_eq_locus.json`） | 标准库 | ~6 s | 逐点 `EQUAL k=…` + `locus:` | 写 `close\switch2\platform_eq_locus.json` |
| 5c | `python close\static_dual\static_dual.py` | 静态对偶世界族（κ=2：3 排列世界+(q,q,q)，L≈0.0957432356）+ 定理 **V_static(κ)=c(2κ−3)，κ∈[3/2, 8/5]**（960 策略/83 间隙多项式非负） | 标准库 + sympy（核间隙多项式） | ~20 s | `[theorem] gaps nonneg=True …`，`dual_cert.json written` | 写 `close\static_dual\dual_cert.json` |
| 6 | `python close\switch2\finalize_certs.py` | gap>0 严格证书汇总（κ=1.65：gap/c≥1.1e-4；κ=1.70：≥2.8e-4） | 标准库 | ~1 s | `gap_cert.json written` | 写 `close\switch2\gap_cert.json` |
| 7 | `python close\switch2\gap_cert.py 1.65` | 复跑 κ=1.65 的顺序 B&B 上界（2704 盒，margin 2.2e-5 acc） | numpy/scipy | ~20 s | `B&B ok=True boxes=2704 …` | 覆盖 `gap_cert.json`（**随后须重跑 #6 恢复汇总格式**） |
| 8 | `python close\switch2\lb_sweep.py` | κ 扫描的精确 Fraction 下界（静态枚举 + 顺序反向归纳） | 标准库 | ~2 s | 各 κ 的 `Ls/c, Lq/c, Ls−Lq` | 屏幕输出 |

> 说明：`gap_cert.py` 的入参是**小数**（如 `1.65`、`1.7`），分数形式（`33/20`）会因 `Fraction("33","20")` 报 TypeError（已知小 bug，见 PAPER 未闭合项外的记录）。

## 2 数值探针（非证书，用于探索/定位，结果可能低估 sup）

| 命令 | 作用 | 耗时 |
|---|---|---|
| `python close\switch2\probe_numerics.py 1.6 1.625 1.7` | κ 数值扫描：LP 下界 + 网格/SLSQP 上界近似 | 每点数十秒到分钟 |
| `python close\switch2\diag.py 1.6` | 切平面 LP 的诊断 + 对偶提取 | 分钟级 |
| `python close\switch2\lb_search.py` | 精确下界搜索（轨道混合枚举） | 秒级 |
| `python seq\cutplane_seq.py` / `python seq\cont_cut.py` | 顺序 165 维切平面 LP（产生 `cutplane_W.npy` / `cutplane_z.npy`） | 分钟到小时级 |
| `python static\cutplane_static.py` / `python cutplane_static.py` | 静态切平面 LP | 分钟级 |
| `python close\seq_ub2\probe_strat.py` 等 | 顺序策略族 float 优化（找 (m,n)） | 分钟级 |

## 3 落盘数据（复核者优先看）

- `static\cert_static.json`：`lower`（4 个有理世界 + 权重 + value）、`upper`（策略 + Bernstein B&B 盒数）。
- `seq\cert_seq.json`：`lower`（14 个有理世界 + 权重 + 287 位分子 value）、`upper`（D 域，1035 盒）、`upper_cube`（整立方体，913 盒）。
- `close\minpoly\minpoly_V.json` / `minpoly_V.txt`：9 次极小多项式系数（低次→高次）。
- `close\stat_cert\stat_cert.json`：驻点盒（半宽 1e-4、外向舍入 10^6）、Krawczyk 检验、Hessian 主子式、盒内 Bernstein 上界。
- `close\stat_cert3\stat_cert3.json`：3 参族（mA=36883/10^6、nB=11963/20000、w=8037/20000，v=0）驻点盒、Krawczyk 检验、Hessian 主子式、盒内 Bernstein 上界、全局根隔离（4 根、不交、0 开盒）。
- `close\switch2\platform_cert.json`：9 个平台格点的世界、权重、`Ls_acc=Lq_acc=2κ−3`，`rule=(0,0,0)`（MAJ）。
- `close\switch2\gap_cert.json`：κ=1.65、1.70 的 L_s、B&B worst、盒数、margin；`platform_eq_locus.json`：更细格点相等轨迹。
- `close\static_dual\dual_cert.json`：静态对偶世界/权重/值、最优响应、上界策略、κ 扫描、定理间隙核验（附 `close\static_dual\RESULT.md`）。
- `close\switch2\bnb_a.json`：κ=1.62 的 chamber 感知 B&B 记录（120001 盒，未闭合，仅数值）。
- `close\switch2\exact_lower.json`、`probe_results.json`、`diag_results.json`：下界与数值探针记录。

## 4 已知小坑

- `close\switch2\gap_cert.py` 传分数入参会报 TypeError：用小数（`1.65`）。
- 运行 `gap_cert.py` 会覆盖 `close\switch2\gap_cert.json`（原始报告格式），需再跑 `finalize_certs.py` 恢复汇总格式。
- 重跑 `stat_cert.py` / `stat_cert3.py` 会重写各自 `stat_cert.json` / `stat_cert3.json`（内容确定性）。
- `probe_numerics.py` 的 sup 是网格/SLSQP 近似，可能**低估**，不是证书；结论以证书文件为准。

## 5 R5–R9 严格证书复算入口

均在实验根目录运行（`$env:OMP_NUM_THREADS=4`；Windows 用 `python`）；每轮顶层有 `RESULT.md` 汇总，分方向目录各有 `RESULT.md`。下表为实测入口（exit 0 表示末行/PASS 行通过）：

| 轮 | 命令 | 证明什么 | 依赖 | 实测耗时 | 期望 |
|---|---|---|---|---|---|
| R5 | `python close\round5\platform_end\check_platform_end.py` | 平台区间 [3/2,1+h*]、平台终点、静态 ψ 窗口 [1+h*,h_q] | 标准库+sympy | ≈14 s | 4 行 PASS |
| R5 | `python close\round5\window_static_ext.py` | 静态 960 策略 E−ψ≥0 于 [LO,HI]⊇[h*,h_q] | 标准库 | ≈2 s | PASS |
| R5 | `python close\round5\window_seq_ext.py` | 顺序 6912 策略 gap'≥0 于 [LO,HI] | 标准库 | 十几秒 | PASS |
| R5 | `python close\round5\seq_gap\window_zero_gap.py` | 顺序侧窗口 + h_q 机制 | 标准库 | 秒级 | PASS |
| R5 | `python close\round5\seq_gap\cert_gap2.py` | κ=1.64 gap>0 证书（历史） | 标准库 | ≈90 s | PASS |
| R5 | `python close\round5\static_dual_general_k.py` | 4 个一般 κ 有理先验精确下界 | 标准库 | 秒级 | PASS |
| R6 | `python close\round6\kstar_struct\mechanism.py` | h_q 机制（6 条 σ_adapt，G(h)） | sympy | 秒级 | PASS |
| R6 | `python close\round6\static_window\check_static_window.py` | 静态 ψ 窗口先验证书 [h*,2/3] | 标准库 | 秒级 | PASS |
| R7 | `python close\round7\kstar_struct\check_local_kstar.py` | κ*=1+h_q（ε0=1/100，gap_F≥(35/4374)Δ²，27 项） | 标准库 | ≈1–2 min | ALL PASS，exit 0 |
| R7 | `python close\round7\static_window\check.py` | 静态窗口 1.70/1.75/1.80/2 点证书 | 标准库 | 分钟级 | PASS |
| R7 | `python close\round7\static_window\indep_check_interval.py` | 1.70/1.75/1.80 独立区间复核 | 标准库 | ≈1 min | PASS |
| R7 | `python close\round7\static_dual_analytic\check_r7.py` | 18 个有理 κ 对偶下界 + KKT 残差 | 标准库+sympy | 秒到分钟 | PASS |
| R7 | `python close\round7\vseq_algebra\vseq_algebra.py` | V_seq KKT 6 元系统与数值解 | sympy+numpy | ≈34 s | exit 0 |
| R8 | `python close\round8\static_window\check_r8b.py` | 6 设计证书 1.674/1.675/1.68 | 标准库 | 分钟级 | exit 0，3 STRICT |
| R8 | `python close\round8\lead_check\indep_check_r8.py` | 1.674 独立复核（自写多项式 + Fraction B&B） | 标准库+numpy | ≈2 min | 叶子界一致 |
| R8 | `python close\round8\static_dual_analytic\check_r8.py` | R8 对偶点盒 Krawczyk/E−L 采样 | 标准库 | 分钟级 | exit 0 |
| R8 | `python close\round8\kstar_struct\check_r8_tight.py` | R8 c_proof=0.028492 | 标准库 | 分钟级 | ALL PASS |
| R8 | `python close\round8\vseq_algebra\vseq_r8.py` | R8 V_seq 消元链（t/s 43 次候选） | sympy | ≈5 s | exit 0 |
| R9 | `python close\round9\static_window\check_r9.py` | 静态窗口 1.669/1.670/1.672/1.674/1.675/1.68 六点 STRICT | 标准库 | 秒到分钟 | 6 PASS / 0 OPEN，exit 0 |
| R9 | `python close\round9\static_window\validate_env.py` | 包络安全校验（随机盒网格对账，最薄余量 3.12e-3） | 标准库 | 秒级 | PASS |
| R9 | `python close\round9\static_dual_analytic\check_r9.py` | 对偶连续段 [1.82,2.00] + 单点 1.72 + 切换点状态（`--recompute` 复算） | 标准库+numpy/scipy | 回放秒级；复算分钟级 | 5 PASS / 3 OPEN，exit 0 |
| R9 | `python close\round9\kstar_struct\check_r9_tight.py` | c_proof=0.118510（ε0=1/100）、0.109881（ε0=1/50） | 标准库 | ≈10 s | ALL PASS，exit 0 |
| R9 | `python close\round9\vseq_algebra\vseq_r9.py` | t*/s* 43 次不可约 + V 消元链状态 | sympy | ≈270 s | exit 0 |
| R9 | `python close\round9\vseq_algebra\check_r9.py` | xA 48 次二元因子复核 | sympy | ≈27 s | exit 0 |
| R9 | `python close\round9\lead_check\lead_cross_r9.py` | 细网格数值交叉定位（仅数值） | numpy/scipy | 分钟级 | 数值扫描 |
| 数值 | `python close\round9\static_window\opt_weights.py` | LP 权重寻优 + 有理化（候选，不进证书） | numpy/scipy | 分钟级 | 输出候选 |
| 数值 | `python close\round9\static_window\cross_kkt.py` | 交叉扫描 + 固定计划一元三次 | sympy | 秒级 | 写 cross_kkt.json |

**R5–R9 落盘证书（复核者优先看）**：

- `close\round5\platform_end\`：`platform_end.json`、`block{1,2,3}_*.json`、`RESULT.md`；`close\round5\window_static_ext.json`、`window_seq_ext.json`。
- `close\round7\kstar_struct\check_local_kstar.json`（27 项）、`close\round7\static_dual_analytic\cert_points.json`。
- `close\round8\static_window\r8gen.json`、`close\round8\static_dual_analytic\krawczyk_coverage.json`、`cert_e.json`、`switch.json`。
- `close\round9\static_window\cert_r9.json`（6 点 STRICT，含 wd/wp/U/ψ/margin/分裂）、`opt_weights_r9.json`、`cross_kkt.json`。
- `close\round9\static_dual_analytic\cert_interval.json`（[1.82,2.00] 连续段，`L0_min` 精确有理）、`switch_r9.json`。
- `close\round9\kstar_struct\check_r9_tight.json`（D_U、L_M、L_uv、α*、c_proof、ε0=1/100 与 1/50 两套）。
- `close\round9\vseq_algebra\vseq_r9.json`、`Pt_43_coeffs.txt`、`Ps_43_coeffs.txt`、`xA48_bivariate.txt`。
- `close\round9\RESULT.md`（R9 总报告）、`close\round9\draft\PAPER_ADDENDUM_R9.md`（可并入正文的定理化草稿）。

**R5–R9 已知小坑**：

- R5–R9 目录下的 `.log`（`round5\static_game_162.log`、`round8\lead_check\kink_lp.log`、`round9\vseq_algebra\r9_run.log`）与 `round7\vseq_algebra\pool_best.npy`（2.4 MB 数值池缓存）是运行副产物，**未纳入提交**；不影响任何证书。
- `vseq_r9.py` 全链约 270 s；中间结果落 json 后 `check_r9.py` 可单独复核 xA 48 因子（≈27 s）。
- 严格证书链均无浮点（Fraction / 整数区间）；任何 `probe_*.py`、`opt_weights.py`、`kink_lp.py`、`lead_cross_r9.py` 仅数值探针，不进证书。
- `round9\static_window\check_r9.py` 的一行 PASS/OPEN 输出中 `κ=1.67` 等价 1.670；`wd/wp` 是每支权重（3wd+3wp=1）。

## 5b R10–R20 严格证书复算入口

均从实验根目录运行（`OMP_NUM_THREADS=4`，Python 3.12；`python` 需带 sympy/numpy/scipy）。各轮顶层 `RESULT.md` 为汇总，分方向目录另有 `RESULT.md`。

| 轮 | 命令 | 证明 / 产出什么 | 期望 |
|---|---|---|---|
| R10 | `python close\round10\static_window\check_r10.py` | 静态窗口 1.6685/1.668/1.6675 等复算（约 98 s） | PASS=5 OPEN=1，exit 0 |
| R10 | `python close\round10\static_dual_analytic\check_r10.py` | 对偶三段 27 中心；`--recompute` 复算 | PASS，exit 0 |
| R10 | `python close\round10\vseq_algebra\check_r10.py` | `K` 因子 deg_t=39/deg_V=6；deg(V*)≤258（约 24 s） | exit 0 |
| R10 | `python close\round10\kstar_struct\check_r10_tight.py` | ε0=1/32，c_proof≈0.109881（约 21 s） | ALL PASS，exit 0 |
| R11 | `python close\round11\static_window\check_r11.py` | 1.668 STRICT、1.669 加厚（约 97 s） | PASS=8 OPEN=1，exit 0 |
| R11 | `python close\round11\static_dual_analytic\check_r11.py` | 对偶 44 中心（`--recompute` 约 7.5 min） | exit 0 |
| R11 | `python close\round11\vseq_algebra\check_r11.py` | 历史一般纤维证书；**其 V∉Q(t*)/Q(s*) 与 xA∉Q(t*) 三条结论已被 R13/R14 推翻**（约 38 s） | exit 0（历史） |
| R11 | `python close\round11\kstar_struct\check_r11_tight.py` | ε0 先验窗边界（约 28 s） | ALL PASS，exit 0 |
| R12 | `python close\round12\static_window\check_r12.py` | 静态窗口标准证书（含 1.6674 STRICT）+ h=2/3 解析上界 + R12d 右端精确 =5/3 符号证明（实测 167.9 s） | PASS=9 OPEN=3，exit 0 |
| R12 | `python close\round12\static_window\r12_tighten.py` | **1.6675 最大堆补强 → STRICT（约 26 s）** | exit 0 |
| R12b | `python close\round12\static_window\r12_tighten_16674.py` | **1.6674 最大堆补叶（默认 28/85·1/255，约 16 s）→ STRICT** | 写 `cert_r12_16674.json` |
| R12c | `python close\round12\static_window\r12_tighten_16674.py 3000 16670/10000 3160/9547 67/28641 cert_r12_1670.json` | **1.6670 最大堆补叶 → STRICT（约 18 s；R12c 显式复核点）** | 写 `cert_r12_1670.json` |
| R12d | `python close\round12\static_window\r12_static_end_exact.py` | **静态 ψ 窗口右端精确 = κ=5/3（h=2/3）的符号恒等式 + 紧集连续性证明（14 项 PASS，约 1 s）** | 写 `r12_static_end_exact.json` |
| R12 | `python close\round12\static_window\r12_probe.py` | 历史数值 LP 探针（非证明链；旧交叉估计已被严格证书取代）（约 38 s） | 写 `r12_probe.json` |
| R12 | `python close\round12\static_window\r12_probe_cut.py` | 1.6674 历史切平面+SLSQP 候选 sup（仅数值；已被 STRICT 证书取代）（约 40 s） | 写 `r12_probe_cut.json` |
| R12b | `python close\round12\static_window\r12_h23_exact.py` | **h=2/3 上界解析证明，与对偶下界合并得 F_s(5/3)=25/81**（约 1 s） | 12 项 PASS，写 `r12_h23_exact.json` |
| R12 | `python close\round12\static_window\r12_validate.py` | Taylor3 外包络安全校验 | PASS |
| R12 | `python close\round12\static_dual_analytic\check_r12.py` | **对偶连续段 [1.70,2.00]，48 中心**（回放 0.2 s；`--recompute` 逐中心） | exit 0 |
| R12 | `python close\round12\vseq_algebra\check_r12.py` | V 序列代数，f 在 QQ(t)[V] 不可约（28 PASS） | exit 0 |
| R12 | `python close\round12\kstar_struct\check_r12_tight.py` | ε0=1/30 路线 c floor=3/5 历史记录（40 PASS / 2 OPEN，约 35 s）；**R18 更正：P0 仅 h≥228/341 可行，整条带覆盖见 R18** | exit 0（历史标签已注明） |
| R13–R15 | `python close\round13\vseq_algebra\check_r13.py` | **V*=R(t*)∈Q(t*)、deg(V*)=43、f(t*,V)=(V−R)Q5（Q5 不可约）**；**s*=S(t*)、xA*=XA(t*)、m*=M(t*)、n*=N(t*)、λ*=Λ(t*) 全在 K=Q(t*) 且各坐标次数 43**；**六个 43 次极小多项式显式展开、本原、精确消失且 mod 163 不可约**（9 步，总约 65 s） | 9/9 PASS，exit 0 |
| R15 重建 | `python close\round13\vseq_algebra\expand_minpolys.py` | 可选：用精确结式重建 6 个极小多项式（6 进程约 151 s），写 `minpoly_{V,xA,s,m,n,lam}.{json,txt}` 与 `minpoly_all_summary.json` | exit 0 |
| R16 | `python close\round16\orbit_cover\orbit_cover.py` | **过渡带 h∈[2/3,7/10]（κ∈[5/3,1.70]）静态对偶统一下界 F_s≥5543/18000**：固定有理先验 t=3/10,q=0，960 策略精确区间枚举，<6 s | `orbit_cover.json`，PASS |
| R17 | `python close\round17\full_cover\full_cover.py` | **整段 h∈[2/3,1]（κ∈[5/3,2]）静态对偶统一严格下界 F_s≥49/162≈0.302469**：单一有理先验 t=1/3,q=0，960 策略精确区间枚举，不使用 Krawczyk，约 6 s | `full_cover.json`，PASS |
| R17 | `python close\round17\audit_r12\audit_r12.py` | **R12 48 中心覆盖口径审计**：48 中心标志全 True、闭盒连续覆盖 `[279/400,201/200]`、精确 `L0_min≈0.345212816356`；确认 Krawczyk 仅认证中心点根，连续下界来自固定先验腔室检查 + 策略区间枚举，<1 s | `audit_r12.json`，PASS |
| R17 | `python close\round17\check_r17.py` | 一键运行上述两项，输出 `R17 check: 2/2 PASS` | 2/2 PASS，约 6 s |
| R18 | `python close\round18\audit_r12_route_c\audit_r12_route_c.py` | **R12 路线 c P0 可行域审计**：`h_req=228/341`、`h=2/3` 违反 `2/1023`；旧 L 与右段余量复算，旧证书仅覆盖 `[228/341,HHI30]`，<1 s | `audit_r12_route_c.json`，PASS |
| R18 | `python close\round18\piecewise_cover\build_cover.py` | **ε0=1/28 分段先验候选生成**：80 段、逐段数值定点 `t`（scipy 仅候选定位），写 `cover_segments.json`，约 11 s | `cover_segments.json`，PASS |
| R18 | `python close\round18\piecewise_cover\verify_cover.py` | **ε0=1/28 严格证书**：重算 80 段 × 960 策略精确枚举、精确余量、q 单调性与 B&B 适用条件；覆盖 `[2/3,67101/100000]∋[2/3,HHI28]`，最小精确余量 `9.3625e-8`，约 3 s | `certificate.json`，PASS |
| R18 | `python close\round18\check_r18.py` | 一键运行路线 c 审计 + 分段先验证书，输出 `R18 check: 2/2 PASS` | 2/2 PASS，约 3.4 s |
| R19 | `python close\round19\dual_switch\build_r19.py` | **可选重建**：scipy 仅定位候选，写 `r19_certificate.json`（核心 30 叶）；约 30 s | `r19_certificate.json`，PASS |
| R19 | `python close\round19\dual_switch\verify_r19.py` | **R19 精确证书复核**：960 策略 89 类、入口/切换点/30 核心叶、85 差类非活动严格正性；只读 JSON + Fraction/sympy 重算，不使用旧 `ivutil`；约 39 s | `ok:true,n_fail:0`，exit 0 |
| R19 | `python close\round19\check_r19.py` | 一键运行 R19 精确复核并核对标记，输出 `R19 dual switch: PASS` | PASS，约 43 s |
| R20 | `python close\round8\static_dual_analytic\check_r8.py` | 修复 `ivutil.IV.__pow__` 后的历史回放（Krawczyk/interval slack/switch） | replay PASS |
| R20 | `python close\round9\static_dual_analytic\check_r9.py --recompute` | 修复后 R9 对偶 II 19 中心 + I 1 中心全量复算 | PASS（3 OPEN 不变） |
| R20 | `python close\round10\static_dual_analytic\check_r10.py --recompute` | 修复后 R10 对偶 3 闭合段 27 中心复算 | PASS |
| R20 | `python close\round11\static_dual_analytic\check_r11.py --recompute` | 修复后 R11 对偶 3 闭合段 44 中心复算（约 5 分钟量级） | PASS |
| R20 | `python close\round12\static_dual_analytic\check_r12.py --recompute` | 修复后 R12 对偶 3 闭合段 48 中心复算（约 5 分钟量级） | PASS |
| R20 | `python close\round12\static_dual_analytic\check_r12.py` | 回放 R12 全部条目；现打印更正后的“包含自 1.6975 / 1.6965 起” | exit 0，6 行 |
| R20 | `python close\round20\ivutil_audit\recertify_r20.py` | 可选重建：按存储精确根重验 `switch_r12.json` 147 条入口细盒，写 `r20_certificate.json` | 修正 14 条 true→false，bracket 1.7000/1.6975/1.6965 |
| R20 | `python close\round20\ivutil_audit\verify_r20.py` | 独立重认证：16 项单测 + R8/R11/R12 确定性重验 + 证书一致性 | `R20 ivutil audit: PASS`，约 49 s |
| R20 | `python close\round20\check_r20.py` | 一键运行 R20 重认证并核对标记 | PASS，约 49 s |

**R10–R12 落盘证书（复核者优先看）**：

- `close\round12\static_window\cert_r12_tight.json`（1.6675 STRICT，margin 1.6015e-7）、`cert_r12_16674.json`（1.6674 STRICT，1.3853e-7）、`cert_r12_16673.json`（1.6673 STRICT，2.0678e-7）、`cert_r12_16672.json`（1.6672 STRICT，2.5404e-7）、`cert_r12_1670.json`（1.6670 STRICT，1.6281e-7）、`cert_r12_166683.json`/`cert_r12_166685.json`/`cert_r12_16669.json`（R12c 冗余显式复核点）、`cert_r12.json`、`r12_probe.json`、`r12_probe_cut.json`、`r12_h23_exact.json`（R12b 解析上界）、`r12_static_end_exact.json`（R12d 右端精确 =5/3，14 项 PASS）、`r12_kkt.json`、`r12_upper.json`。
- `close\round12\static_dual_analytic\coverage_r12.json`（48 中心）、`cert_interval.json`、`switch_r12.json`、`relation_r12.json`、`RESULT.md`。
- `close\round12\vseq_algebra\r12_results.json`（历史因子记录；其中 V∉Q(t*)/Q(s*) 结论已被 R13/R14 推翻）、`RESULT.md`。
- `close\round12\kstar_struct\check_r12_tight.json`（40 PASS / 2 OPEN）、`RESULT.md`。
- `close\round13\vseq_algebra\verify_R.json`、`kkt_root_cert.json`、`R_identity_cert.json`、`q5_irreducible_cert.json`、`R_hensel.json`、`f_biv.json`、`RESULT.md`（R13：V*=R(t*)∈Q(t*)、deg=43、1+5 分解）；`minpoly_{V,xA,s,m,n,lam}.{json,txt}`、`minpoly_all_summary.json`、`minpoly_verify.json`（R15：六个 43 次极小多项式显式展开与独立复核）。
- `close\round13\vseq_algebra\R1p.json`、`s_roots_421.json`、`S_hensel.json`、`verify_S.json`、`S_identity_cert.json`、`kkt_field.json`、`verify_kkt_field.json`、`kkt_field_identify_cert.json`、`RESULT.md`（R14：六坐标全在 K、次数均 43；失败候选 `R_candidate.json` 仅留痕不引用）。
- `close\round16\orbit_cover\orbit_cover.json`、`RESULT.md`（R16 过渡带下界）。
- `close\round17\full_cover\full_cover.json`、`RESULT.md`（R17 整段单先验下界 49/162）；`close\round17\audit_r12\audit_r12.json`、`RESULT.md`（R12 覆盖口径审计）；`close\round17\RESULT.md`。
- `close\round18\audit_r12_route_c\audit_r12_route_c.json`、`RESULT.md`（R18 路线 c P0 可行域缺口：`h=2/3` 违反 `2/1023`）；`close\round18\piecewise_cover\cover_segments.json`、`certificate.json`、`RESULT.md`（R18 80 段固定先验、ε0=1/28、最小精确余量 9.3625e-8）；`close\round18\RESULT.md`。
- `close\round19\dual_switch\r19_certificate.json`（R19 精确证书，843,481 bytes；入口 `h∈[6957/10000,6958/10000]`、pair-I/switch1 `h∈[7587/10000,7589/10000]`、核心 `h∈[7589/10000,7961/10000]` 30 叶、switch2/pair-II `h∈[7961/10000,7963/10000]`、85 差类非活动最小下界 `147374420561/250000000000000`）、`dual_switch\RESULT.md`、`close\round19\RESULT.md`。
- `close\round20\ivutil_audit\r20_certificate.json`（R20 审计证书：16 项精确单测；R8 7 点/4 区间/7 cert_e 行不变；R11 50 条入口细盒 0 漂移；R12 147 条入口细盒 39 true、14 条旧假阳性已改 false，bracket 1.7000/1.6975/1.6965）、`r20_core.py`、`recertify_r20.py`、`verify_r20.py`、`close\round20\check_r20.py`、`close\round20\RESULT.md`；以及更正后的 `close\round12\static_dual_analytic\switch_r12.json`（新增 `r20_ivutil_recert` 块）。
- `close\round12\RESULT.md`（R12 总表与剩余缺口）；`close\round10\RESULT.md`、`close\round11\RESULT.md`、`close\round13\RESULT.md` 保留各轮净进展。

**R10–R12 已知小坑**：

- `python` 默认可能指向不含 sympy 的 sandbox runtime；须用带 sympy 1.14 / numpy / scipy 的 Python 3.12 解释器。
- `r12_tighten.py` 固定主案例 1.6675（42/131·5/393）；`r12_tighten_16674.py` 为通用最大堆补叶脚本：默认 1.6674（28/85·1/255，STRICT），可选参数 `max_leaves kappa wd wp out_name` 复算 1.6673/1.6672/1.6670；旧失败权 513/1600·61/4800 已弃用。R12d 已解析证明静态 ψ 窗口右端精确为 κ=5/3（h=2/3），故这些 STRICT 点均为冗余显式复核，无“可能仍在窗内/窗外”的 OPEN 争议。
- `r12_h23_exact.py` 为 R12b 新增：h=2/3 交叉点对角纯支计划全域上界的纯符号解析证明，闭合 F_s(5/3)=25/81；`r12_static_end_exact.py` 为 R12d 新增：静态 ψ 窗口右端精确 =5/3 的 14 项符号验证；`r12_upper.py` 的 4000 盒 B&B 仅保留为历史尝试。
- `r12_probe.py`、`r12_probe.json` 仅数值探针，不进证明链；严格判断以 `r12_static_end_exact.json`、`cert_r12_1670.json`、`cert_r12_16674.json` 等证书与 `check_r12.py` 为准。
- R13/R14/R15 的 `verify_R.py` 只依赖 `f_biv.json` 与 `R_hensel.json`（0.89 s）；`verify_S.py` 依赖 `R1p.json` 与 `S_hensel.json`（0.83 s）；`cert_kkt_root.py` / `cert_R_identify.py` / `cert_S_identify.py` / `cert_kkt_field_identify.py` 全程 Fraction 区间；`cert_q5_irreducible.py` 的不可约性模 `(p=401,t=70)`；`verify_kkt_field.py` 用 `kkt_field.json` 独立验证六 KKT 方程（约 8–10 s）；`kkt_field_construct.py` 重建 `kkt_field.json` 约 82 s（可选）；`expand_minpolys.py` 用精确结式重建六极小多项式约 151 s（可选）；`verify_minpolys.py` 只读落盘文件做本原性、精确消失与 mod 163 不可约验证（约 42 s）；`R_candidate.json` 是已证伪的 CRT 候选，不得引用；`check_r13.py` 会依次重写九个 json 并校验。
- R10–R18 新增文件已随本轮提交并入 PR #18（R5–R18）；R19 与 R20 文件追加至同一 PR #18 分支（R5–R20），等待维护者合并。
- **R20 区间库修复与重认证**：共享 `close\round8\static_dual_analytic\ivutil.py` 的 `IV.__pow__` 已修复：跨零偶次幂现包含 0（`IV(-1,1)**2=[0,1]`、`IV(-2,1)**2=[0,4]`）。R19 继续使用 `r19_core.py` 本地安全 `IV`/`iev`；R8–R12 历史正式证书已用固定库重认证（`check_r9/r10/r11/r12.py --recompute` 全过；`check_r20.py` PASS，约 49 s）。R12 `switch_r12.json` 14 条旧 `inclusion=true` 为旧库漏 0 的假阳性，已改 `false`，其余 39 条仍真，入口首包含点更正为 1.7000/1.6975/1.6965；R12 OPEN 口径与 R19 证书不受影响。旧审计缺口关闭。

## 08 对齐新增入口（2026-12-29）

| 入口 | 命令 | 用途 / 期望 |
|---|---|---|
| 一键复算 | `python reproduce.py` | 依次运行静态证书、顺序证书、V_static 极小多项式、R12 对偶连续段、R12 ε0 紧化、R13/R14/R15 域成员与极小多项式、R16 轨道先验下界、R17 整段单先验与 R12 审计、R18 分段先验与路线 c 审计、R19 切换点与混合活动集证书、R20 旧 ivutil 修复与 R8–R12 重认证 11 组检查并核对标记；本机实测 **11/11 PASS，189.4 s**（R19 组 27.2 s，R20 组 48.1 s） |
| 中文主稿 PDF | `python typeset.py PAPER.md PAPER.html --pdf PAPER.pdf` | 生成 `PAPER.pdf`（中文主稿 v12 打印版，由 Edge 无头打印同内容 HTML） |
| 中文短稿 PDF | `python typeset.py CONCLUSION.md Overview-zh.html --pdf Overview-zh.pdf` | 生成 `Overview-zh.pdf`（v12 结论短稿） |
| 英文 LaTeX 稿与 PDF | `python build_tex.py` | 用 MiKTeX 的 `pdflatex` 两遍编译 `PAPER.tex`，输出 `PAPER-en.pdf`；构建在隔离临时目录中完成，不污染仓库 |
| 独立复核记录 | `REVIEW.md` | 固定版本 `635d180` 的内部独立审查记录（非外部同行评审，非形式化证明），文末追加 R15–R20 补充 |
| 范围与计划 | `PLAN.md` | 08 对齐交付计划（写于 R5–R14 之后，非事前注册） |
| 材料包 | `python review_bundle.py ../../../../../runs/06-review.zip` | 打包核心文件 + `SHA256SUMS`；输出必须在实验目录外且拒绝覆盖已有 zip；本机空目录解包核对 SHA 并在包内跑通 `reproduce.py` |
| 复核包复算 | 解包后在包根目录运行 `python reproduce.py` | 期望 **All 11 checks passed**；包内含 `static/`、`seq/`、`close/`、`exact_static.py` 与核心文档 |

**已知限制**：

- `PAPER.pdf` 是 Markdown/HTML 打印版，`PAPER-en.pdf` 才是 `PAPER.tex` 的 pdfLaTeX 编译产物；两者内容对应的主稿版本一致，但排版与语言不同，不能声称逐字节一致。
- `review_bundle.py` 的 SHA256SUMS 只覆盖当前脚本收集的文件，不含构建临时目录；修改文档后需重新生成 bundle 并复验。
- `REVIEW.md` 仅为仓库内独立脚本复核，不构成外部审稿或形式化证明。
- 一般 κ 切换点与混合段活动集已由 R19 给出严格逐盒证书；R20 已修复旧 `ivutil` 并完成 R8–R12 重认证（旧审计缺口关闭）；ε0>1/25 局部 gap（R18 已到 1/28）、主证明 ε0>1/32、D 下界等仍未闭合项见 `PAPER.md` §10 与 `REPORT.md`；六个 43 次极小多项式已由 R15 展开并复核。
