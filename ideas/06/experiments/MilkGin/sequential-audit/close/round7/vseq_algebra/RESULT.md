# R7：V_seq(κ=2) 闭式 / 代数刻画探索

口径：c=1/5；D(κ)={max_i d_i≤κ}，κ=2 即 h=1 松域；F 单位=acc/c。策略族为 3 参对称计划 (mA,nB,w)，v=1−nB−w，驻点 v=0 精确边界（与 `close/stat_cert3` 一致）。

## 1. 结论（先行）

- **[未闭合]** 本轮未取得 V_seq(2) 的精确极小多项式。参照静态侧 `close/minpoly` 的 resultant/modfactor/LLL 流程，顺序侧的驻点系统比静态侧多一对活跃世界与对偶权重，消元在多变量 resultant 一步超出预算。
- **[已证（符号构造）]** 最优 3 参计划的 KKT 驻点方程组已用 sympy 显式写出（6 未知量：xA,t,s,m,n,λ），并数值求解到残差 1.25e-16。
- **[数值]** V_seq(2) ≈ **0.0826226659 acc = 0.41311333 F**，落在 PAPER 区间 [0.08262261563, 0.08262339847] 与 LP 值 0.08262262004 附近。
- LLL 整数关系扫描（30 位精度）未见低次、小系数的干净多项式关系；d=1/2 的近零残差是有理数逼近，不能作为极小多项式证据。

## 2. 驻点数值解（诊断，非证书）

| 量 | 值 | 说明 |
|---|---|---|
| xA | 0.06419439 | 活跃世界 A：r=(xA,xA,xA)，chamber 0（MAJ） |
| t | 0.29283147 | 活跃世界 B：r=(t,t,s)，chamber 3（J3）；p2/p3 为 S3 置换 |
| s | 0.86931768 | 同上 |
| m (mA) | 0.03667874 | leaf A 权重 |
| n (nB) | 0.59816401 | leaf B 权重，w=1−n=0.40183599 |
| λ | 0.11337025 | A 世界对偶权重；B 世界 1−λ=0.88663 |
| V_acc | 0.0826226659 | KKT 解处 E0A=E3B |
| V_F | 0.4131133293 | = V_acc/c |

与 `stat_cert3` 有理固定策略 (mA=36883/1e6, nB=11963/20000, w=8037/20000) 的驻点中心 (0.064161, 0.2928841, 0.8693537) 吻合；差异来自 3 参族数值优化与 LP 全行为策略之差。

## 3. KKT 方程组（sympy 符号，Fraction 系数）

策略 E_a(r;m,n,w) 由 `explore_epoly.E_poly3` 转录（与 poly3.py 字典多项式逐项核对一致）。最优在 v=1−n−w=0 边界，故 w=1−n。

- **内 A**（对角 stratum，chamber 0）：gA_x = ∂E0A/∂xA = 0
- **内 B**（(t,t,s) stratum，chamber 3）：gB_t=∂E3B/∂t=0，gB_s=∂E3B/∂s=0
- **外 m**：F_m = λ eA_m + (1−λ) eB_m = 0
- **外 n**（w=1−n）：F_n = λ(eA_n−eA_w) + (1−λ)(eB_n−eB_w) = 0
- **值**：F_V = E0A(xA) − E3B(t,s) = 0

次数结构：
- E0A 三次于 xA、线性于 m,n；E3B 三次于 t,s、线性于 m,n。
- 内梯度对 m,n 线性；外方程线性于 λ、线性于 m,n。

完整表达式见 `vseq_algebra.json` 的 `stationarity_equations` 与 `system_degrees`。

## 4. 消元尝试与失败点（对照静态 minpoly 流程）

静态侧闭式 L(u,q) 为有理函数，驻点 P=A_uB−AB_u、Q=A_qB−AB_q 是二元多项式，再经 Res_u/Res_q 得到 V 的 9 次不可约多项式。顺序侧本轮走到以下位置：

1. **m,n 反解**：gA_x、gB_t 对 m,n 线性，可解 m=m(xA,t,s)、n=n(xA,t,s) 为有理式；gB_s 作为一致性校验，分子次数 4（`elim_try.py`）。
2. **λ 显式消去**：F_m 线性于 λ，显式 λ=eB_m/(eB_m−eA_m)；代入 F_n 后分子**与 m,n 无关**，因子分解为
   (xA−1)(2xA−1)·H(xA,t,s)，其中 H 三次于 xA/t、二次于 s（`elim_lambda.py`）。
   边界因子 xA=1、xA=1/2 对应 chamber 边界，非可行驻点。
3. **未完成**：剩余 H(xA,t,s)、gB_s 一致性、F_V 三式消去 t,s,xA 需要多变量 resultant；次数与系数膨胀超出本轮预算。`sp.solve` 对完整 6 未知量系统挂起（超时记录为失败点）。

**卡点判断**：静态侧驻点是单一有理比 L(u,q) 的二元极值；顺序侧最坏世界分属两条对称 stratum，外平衡带对偶 λ，系统维度 6，且 r 多项式为三次。未找到静态侧同类的低次有理闭式约简。

## 5. LLL 闭式猜测（[数值]，30 位精度，非证书）

V_F=0.4131133293，手写 LLL 扫描次数 1–12：

| 次数 d | 残差量级 | 系数规模 | 判读 |
|---|---|---|---|
| 1 | 0（1e-60 尺度） | ~2^48 | 有理数逼近，非一次关系 |
| 2 | 0 | ~2^25 | 精度不足，不能判为真二次关系 |
| 3–12 | 1e-12 → 1e-16 | 2^18 → 2^5 | 残差随次数下降，与 LLL 噪声不可分；需 1000+ 位根才能定真伪 |

简单闭式猜想对照（[数值]）：
- ψ(1)=0.691358（ψ 为静态窗口函数，与 V_seq 无明显等式）；
- V_F/V_static_F=0.86296（静态松域常数 0.478716 F）；
- V_acc/(1−2c)=0.137704；
- h_q=0.63529（R5 下界根）与 V_F 无明显线性/有理关系。

## 6. 复算命令

```powershell
$env:OMP_NUM_THREADS=4
$py = "python"
cd ".\close\round7\vseq_algebra"
& $py ".\vseq_algebra.py"     # exit 0，写 vseq_algebra.json（约 36s）
```

文件清单：
- `vseq_algebra.py` — 主交付：KKT 构造、数值解、λ 消元、LLL 扫描、结果落 JSON。
- `vseq_algebra.json` — 驻点数值解、方程组表达式、次数、LLL 扫描、消元状态。
- `explore_epoly.py` — sympy 转录 E_a 并与 poly3 字典多项式核对。
- `explore2_reduce.py` — 两条对称 stratum 上的化简与参数梯度。
- `opt_num.py` / `check_num.py` — numpy 向量化评估与 SLSQP 诊断（非证书）。
- `solve_kkt_num.py` — KKT 数值求解（λ=0/1/自由 三假设对照）。
- `elim_try.py` / `elim_lambda.py` — m,n 与 λ 消元步骤记录。
- `minpoly_guess.py` / `elim_solve.py` — LLL 扫描与 solve 可行性试探（诊断）。

## 7. 未闭合项

- **精确极小多项式未取得**：H(xA,t,s) 三式的多变量 resultant 未计算；若继续，需先把内 B 的 t,s 从 gB_t,gB_s 解析解出（二次系统，可能带根号），再评估 H 的消元次数。
- **精度不足**：LLL 用 30 位根；静态 minpoly 流程用 1500 位 Decimal 定关系。要判定 d≤9 是否真有整系数关系，需先得到高精度根（依赖上一步精确消元）。
- **活跃集未独立证明**：两条 stratum 同时活跃来自数值 KKT 解与 stat_cert3 全局根隔离（4 根、不交、0 开盒）的交叉核对；参数空间 (mA,nB,w) 本身未做区间认证（沿用 stat_cert3 未闭合项）。
- 未改动 R5/R6 任何文件；未 push、未开 PR、未做 git 操作。
