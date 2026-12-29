# Round 13–15 · 方向 3：V_seq(2) 的显式域成员、精确次数、全 K 闭合与六个 43 次极小多项式（close/round13/vseq_algebra）

口径：`c=1/5`；`κ=2, h=1`；`V=E0A=E3B=V_acc`，`V_F=5·V_acc`。HP 根沿用 R10：
`t*=0.29283146582607599337251205789`，`s*=0.869317680158503693373797002923`，
`xA*=0.0641943875173785029858924451024`，`V*=0.0826226658548702000674873514187`，
`residual_max=7.68e-122`。

## 一句话结论

**[已证，R13+R14]**
\[
V^*=R(t^*)\in K:=\mathbb Q(t^*),\qquad \deg(V^*)=43,
\]
且 R14 进一步证明
\[
s^*=S(t^*),\quad x_A^*=X_A(t^*),\quad m^*=M(t^*),\quad n^*=N(t^*),\quad \lambda^*=\Lambda(t^*)
\]
全部属于同一个 43 次域 `K=Q(t*)`（各自是显式有理系数多项式在 `t*` 的取值），并且
\[
\mathbb Q(t^*)=\mathbb Q(s^*)=\mathbb Q(x_A^*)=\mathbb Q(m^*)=\mathbb Q(n^*)=\mathbb Q(\lambda^*)
=\mathbb Q(V^*)=K,
\]
六个 KKT 坐标的代数次数全部为 **43**。因此 R11 的三条非成员结论
`V*∉Q(t*)`、`V*∉Q(s*)`、`xA*∉Q(t*)` **全部被反例推翻**（其中第一条已由 R13 推翻，后两条由 R14 推翻）。

在 `K[V]` 上，R13 的 1+5 分解仍成立：
\[
f(t,V)=(V-R(t))\,Q(t,V)\pmod{P_t(t)},\qquad \deg_V Q=5,\quad Q \text{ 在 }K\text{ 上不可约}.
\]

## R13 证明链（V* 的域成员与次数）

### 1. 显式有理多项式 `R(t)`（p-adic Hensel 提升）

- R10 的唯一 V-承载因子 `f(t,V)`：`deg_t=39, deg_V=6`，从 R10 落盘结果重建为 `f_biv.json`
  （`coeffs_V_asc` 为 `V^j t^k` 升幂系数，`Pt_desc` 降幂）。
- 在 `F_p[t]/(Pt)` 上取 `p=421` 的唯一线性支，做 p-adic Newton 提升到 2400 位后有理重构，
  得 43 项有理系数多项式 `R(t)`（`deg_t≤42`，分子/分母约 300 位）；见 `hensel_lift.py`、`R_hensel.json`。
- **精确验证**（`verify_R.py`）：在 `QQ[t]/(Pt)` 中用 sympy 精确 Horner 归约，得到
  `f(t,R(t))≡0 mod Pt`。输出 `is_zero=True`，耗时 0.82–0.83 s（`verify_R.json`）。
  注意：`R_candidate.json` 是早先 6 素数 CRT 的失败候选，**已证伪，不引用**。

### 2. 严格同一化 `V*=R(t*)`

两步精确有理区间证书，全程 `Fraction`，不用浮点证书：

1. **KKT 根 Krawczyk 证书**（`cert_kkt_root.py`、`kkt_root_cert.json`）：
   对 R7 的 6 变量 KKT 方程组 `EQ`，取 R10 的 30 位 HP 点为中心、半径 `10^-25` 的有理盒 `X`，
   以四舍五入到分母 `10^15` 的近似逆 `Y` 计算 Krawczyk 算子 `K(X)`，验证
   `K(X)⊂int(X)`（各分量严格包含，最大 `K` 宽度 `2.2198618128614445e-40`）。
   故 `EQ` 在 `X` 内**恰有一个**解 `x*`。
2. **同根判别**（`cert_R_identify.py`、`R_identity_cert.json`）：
   `R(t*)` 的区间由 `t∈X_t` 及 `R` 精确有理系数求值得到，宽度 `8.296657e-8`。
   将 `V*` 区间与该区间取凸包 `I_V`，在 `X_t×I_V` 上精确求
   `f_V=∂f/∂V∈[465.23167848936055, 465.2380196813582]>0`。
   因 `f_V` 在盒上恒正，`f(t*,·)` 在 `I_V` 上至多一个根；`V*` 与 `R(t*)` 都是根，故 **`V*=R(t*)`**。

### 3. `f(t*,V)=(V-R(t*))Q_5` 且五次因子在 `K` 上不可约

- 在 `K[V]` 中做精确综合除法，余项 `≡0`（`cert_q5_irreducible.py`，0.83 s）；故 `f=(V−R)Q` 在 `K[V]` 精确成立。
- 取素理想 `(p=401, t=70)`（`Pt(70)·401≠0`，`R(70)=59`），约化得
  `Q̄(V)=143V^5+350V^4+253V^3+20V^2+163V+165∈F_401[V]`，不可约
  （`q5_irreducible_cert.json`）。模素理想降次保值，故 `Q(t*,V)` 在 `K` 上不可约，次数 5。

### 4. `deg(V*)=43`

- `Pt` 是 43 次 QQ 不可约（R10/R11 的精确分解 + mod p 见证），`[K:Q]=43` 为素数。
- `V*=R(t*)∈K`，故 `deg(V*)∈{1,43}`。
- 若 `V*=r∈Q`，则 `Pt | f(t,r)` 且 `deg_t f(t,r)≤39<43`，迫使 `f(t,V)` 在 `QQ[t,V]` 有线性因子，与 `f` 在 `QQ(t)[V]` 不可约矛盾。故 **`deg(V*)=43`**，且 `Q(V*)=K`。
- 极小多项式为 `m_V(V)=Norm_{K/Q}(V−R(t))`，次数 43；R15 已显式展开为本原整系数多项式（见下）。

## R14 证明链（s*、xA*、m*、n*、λ* 全在 K）

### 5. 显式 `S(t)` 与精确关系式验证

- 用 R7 的 `gA_x, gB_t` 线性消去 `m,n` 得 `m,n(xA,t,s)`，代入 `F_n` 消 `λ` 得 `H=0`；对 `H` 与
  `Gs:=num(gB_s(xA,t,s,m(xA,t,s),n(xA,t,s)))` 关于 `xA` 取结式并剥离 `t−s`，得到
  `R1p(t,s)`（`deg_t=9, deg_s=6`，48 项；`s_field_probe.py` 重建，`R1p.json`）。
- `p=421` 时 `R1p(β,s)` 的 DDA 首因子 `h1` 次数为 1，`L_t=F_421[t]/(Pt)` 中唯一线性根向量长 43
  （`s_field_probe.py 421`，`s_roots_421.json`）；`s_hensel_lift.py` 提升到 2400 位并有理重构得 43 项
  `S(t)`（`S_hensel.json`，`deg_t≤42`）。
- **精确验证**（`verify_S.py`、`verify_S.json`）：在 `QQ[t]/(Pt)` 中逐次 Horner 归约，
  `R1p(t,S(t))≡0 mod Pt`，`is_zero=True`（0.83 s）。数值上
  `S(t*)=0.869317680158503693373797002922802884140697...`，与 30 位 `s*` 差 `−1.971e-31`
  （来自输入 `s*` 截断）。

### 6. 严格同一化 `S(t*)=s*`

- `R1p(t*,s*)=0`：`R1p` 是 `Res_{xA}(H,Gs)` 去掉 `t−s` 后的因子；KKT 根处 `H=Gs=0`，且小盒中
  `t*∈[0.2928…]` 与 `s*∈[0.8693…]` 不交，`t*−s*≠0`，故 `s*` 是 `R1p(t*,·)` 的根。
- `cert_S_identify.py` / `S_identity_cert.json`：在 R13 的 KKT 小盒 `X`（半径 `10^-25`）的 `X_t` 上
  精确求值 `S(t*)` 得区间 `[0.8693176799793615, 0.8693176803376459]`（宽 `3.582844e-10`），
  与 KKT 的 `s` 分量区间相交；取凸包 `I_s`，在 `X_t×I_s` 上精确求
  `∂R1p/∂s∈[−2.68268496349062, −2.6826848804729466]<0`（固定负号）。
- 故 `R1p(t*,·)` 在 `I_s` 上至多一个根；`s*` 与 `S(t*)` 均为根 ⇒ **`s*=S(t*)`**，于是 `s*∈K`。
  又 `S(t)` 在 `kkt_field.json` 中为 42 次非零多项式，`Pt` 不可约 43 次 ⇒ `s*∉Q` ⇒ **`deg(s*)=43`**，
  且 `Q(s*)⊆K` 同次数 ⇒ **`Q(s*)=K`**；因 `V*=R(t*)`，还得到 **`V*∈Q(s*)`**（直接反驳 R11 的 `V*∉Q(s*)`）。

### 7. 六个 KKT 坐标全在 K：`xA*,t*,s*,m*,n*,λ*`

- `H` 关于 `xA` 是**一次**：`H=h_1(t,s)x_A+h_0(t,s)`（`h1,h0` 均为 `t,s` 的 3 次多项式）。
  在 `K=QQ[t]/(Pt)` 中求逆 `h_1`，得显式多项式
  \[
  X_A(t)=-h_0(t,S(t))\,h_1(t,S(t))^{-1}\pmod{P_t(t)}\in K
  \]
  （`XA` 为 43 项、42 次非零有理系数多项式；`kkt_field_construct.py`，`kkt_field.json`）。
- 将 `xA=XA(t), s=S(t)` 代入由 `gA_x=gB_t=0` 解出的 2×2 线性系统，得 `m=M(t), n=N(t)∈K`；
  再由 `F_m=0`（对 `λ` 一次）得 `λ=Λ(t)∈K`。所有运算在 `K` 中精确进行，结果均为 43 项、42 次非零多项式。
- **精确方程验证**（`verify_kkt_field.py`、`verify_kkt_field.json`）：把 `kkt_field.json` 的
  `(XA,S,M,N,Λ)` 代回 R7 的六个 KKT 多项式，逐项在 `QQ[t]/(Pt)` 中归约，**六个方程全部精确为 0**
  （`all_EQ_zero=True`，8.05 s）；五个多项式在 `t` 中均为 42 次非零（`all_degree_42_nonconstant=True`）。
- **严格同一化到实际 KKT 根**（`cert_kkt_field_identify.py`、`kkt_field_identify_cert.json`）：
  同一 Krawczyk 证书在半径 `10^-3` 的大盒 `X_large` 上也成立（`K(X_large)⊂int(X_large)`，最大宽度
  `8.973755e-4`），故 `EQ` 在大盒内仍恰有一个根。把上述 K 场坐标在小 `t` 区间 `X_t` 上做精确区间求值：
  `xA` 宽 `1.46e-8`、`s` 宽 `3.58e-10`、`m` 宽 `4.80e-6`、`n` 宽 `1.78e-6`、`λ` 宽 `6.26e-7`，
  全部严格落在 `X_large` 对应分量内；`t*` 自身也在 `X_large` 内。故该 K 场元组就是大盒内唯一 KKT 根 `x*`，
  从而
  \[
  x_A^*=X_A(t^*),\quad s^*=S(t^*),\quad m^*=M(t^*),\quad n^*=N(t^*),\quad \lambda^*=\Lambda(t^*)
  \]
  （以及 `t*` 本身）全部属于 `K`，与 R13 的 `V*=R(t*)∈K` 合并即得六坐标全部在 `K`。
- 每个坐标对应的 `K` 中多项式都是 42 次非零（`kkt_field.json` 中 `xA,s,m,n,lam` 均为 43 项且最高次 42 系数非零）；
  因 `Pt` 不可约 43 次，任何这样的坐标都不可能是有理数，且其次数整除 43，故六个坐标的 Q-次数全为 **43**：
  \[
  [\mathbb Q(x_A^*):\mathbb Q]=[\mathbb Q(t^*):\mathbb Q]=[\mathbb Q(s^*):\mathbb Q]
  =[\mathbb Q(m^*):\mathbb Q]=[\mathbb Q(n^*):\mathbb Q]=[\mathbb Q(\lambda^*):\mathbb Q]
  =[\mathbb Q(V^*):\mathbb Q]=43,
  \]
  且这些域两两相等（均为 `K`）。

## 对旧结论的撤回与影响

- **R11 `V*∉Q(t*)`**：R13 已证伪并撤回；显式 `R(t)` 给出反例。
- **R11 `V*∉Q(s*)`**：R14 已证伪并撤回；`Q(s*)=K` 且 `V*=R(t*)∈K=Q(s*)`。
- **R11 `xA*∉Q(t*)`**：R14 已证伪并撤回；`xA*=XA(t*)∈K`，且 `deg(xA*)=43`。
- R11 三条结论同源的错误判据（由 `QQ(t)[V]` 无一次因子推特化后仍无一次因子，忽略特化降次）作废；
  `deg(V*)≤258` 被精确值 43 取代，`T163` 的 258 次因子记录保留为历史。
- `xA` 的 `Res_s(H,F19)` 48 次二元因子仍含 `t` 的历史记录不再构成缺口：R14 直接给出 `xA*=XA(t*)∈K`，
  其极小多项式可定义为 `m_xA(X)=Norm_{K/Q}(X−XA(t))`（43 次；R15 已显式展开，见下）；
  `Res_t(Pt,g48)` 单变量化不再是必需路线。

## R15 补充：六个 43 次极小多项式显式展开

### 8. 精确结式 → 本原整系数多项式

- 对每个坐标 `y=P_y(t)`（`P_y∈{R,XA,S,M,N,Λ}`），计算
  \[
  M_y(Y)=\frac{\operatorname{Res}_t(P_t(t),\,Y-P_y(t))}{\operatorname{lc}(P_t)^{\deg P_y}},
  \]
  得到首一 43 次有理系数多项式；清分母并除以内容，得到本原整系数多项式 `m_y(Y)`（首项取正）。
  6 个坐标并行计算（`expand_minpolys.py`，`ProcessPoolExecutor` 6 进程），总耗时 **151.15 s**。
- 系数位数（十进制，最小..最大）：`V: 40..76`、`xA: 19..33`、`s: 23..31`、`m: 9..42`、`n: 10..42`、`lam: 27..62`；
  每个多项式恰 44 项（43 次）、本原、首项为正。首项系数分别以
  `V: 5.323...e68`、`xA: 8.519...e20`、`s: 1.599...e22`、`m: 4.86e8`、`n: 1.8e9`、`lam: 5.039...e48` 开始。
- 系数落盘：`minpoly_V.json`、`minpoly_xA.json`、`minpoly_s.json`、`minpoly_m.json`、`minpoly_n.json`、`minpoly_lam.json`
  及对应 `.txt`；汇总哈希/位数见 `minpoly_all_summary.json`。

### 9. 独立复核（`verify_minpolys.py`，`minpoly_verify.json`）

- **精确消失验证**：在 `QQ[t]/(Pt)` 中用纯 `Fraction` 算术计算 `m_y(P_y(t)) mod Pt`，六个坐标全部严格为 0。
- **不可约性见证**：六个多项式模 `p=163` 首项均不降次（43 次），且 `sympy.Poly(..., modulus=163).is_irreducible` 全为真；
  由 Gauss 引理，`m_y` 在 `QQ[Y]` 上不可约，次数 43，正是对应坐标的极小多项式。
- 实测 `verify_minpolys.py` **ALL PASS，42.1 s**；接入 `check_r13.py` 后总复核 **9/9 PASS，64.90 s**。
- R13/R14 已同步勘误到 `close/round11/vseq_algebra/RESULT.md`、`close/round12/vseq_algebra/RESULT.md`、
  `close/round12/RESULT.md`、`close/round11/RESULT.md` 及主稿 `PAPER.md`、`CONCLUSION.md`、`REPORT.md`、`REPRODUCE.md`。

## 复算

```powershell
cd close\round13\vseq_algebra
python check_r13.py
```

复核入口现含 R13+R14+R15 共 9 步（`verify_R`、`cert_kkt_root`、`cert_R_identify`、`cert_q5_irreducible`、
`verify_S`、`cert_S_identify`、`verify_kkt_field`、`cert_kkt_field_identify`、`verify_minpolys`）。本机实测
**9/9 PASS，总 64.90 s**。`kkt_field_construct.py` 从符号方程重新构造 `kkt_field.json` 约 82 s；
`expand_minpolys.py` 重建六个极小多项式约 151 s（6 进程），重建后由 `verify_minpolys.py` 独立核验（约 42 s）。

## 产物清单（均在 `close/round13/vseq_algebra/`）

| 文件 | 内容 |
|---|---|
| `f_biv.json` | R10 因子 `f` 的二元系数与 `Pt` 描述 |
| `hensel_lift.py` / `R_hensel.json` | p=421 Hensel 提升 2400 位，重构 `R(t)` |
| `verify_R.py` / `verify_R.json` | `f(t,R)≡0 mod Pt` 精确符号验证 |
| `cert_kkt_root.py` / `kkt_root_cert.json` | 6 变量 KKT 根的半径 `10^-25` 精确 Krawczyk 证书 |
| `cert_R_identify.py` / `R_identity_cert.json` | `V*=R(t*)` 的区间单调性证书 |
| `cert_q5_irreducible.py` / `q5_irreducible_cert.json` | `f=(V−R)Q5` 与 `Q5` 模 401 不可约证书 |
| `R1p.json` / `s_field_probe.py` / `s_roots_421.json` | R1p(t,s) 与 p=421 线性根探针 |
| `s_hensel_lift.py` / `S_hensel.json` | p=421 Hensel 提升 2400 位重构 `S(t)` |
| `verify_S.py` / `verify_S.json` | `R1p(t,S)≡0 mod Pt` 精确验证与 `S(t*)` 数值 |
| `cert_S_identify.py` / `S_identity_cert.json` | `∂R1p/∂s<0` 唯一化证书，证 `S(t*)=s*` |
| `kkt_field_construct.py` / `kkt_field.json` | 构造 `XA,S,M,N,Λ` 的 K 场表达式并验证六 KKT 方程 |
| `verify_kkt_field.py` / `verify_kkt_field.json` | 独立验证六个 KKT 方程 mod Pt 精确为 0、各多项式 42 次 |
| `cert_kkt_field_identify.py` / `kkt_field_identify_cert.json` | 半径 `10^-3` 大盒唯一性 + 区间包含证书，证六坐标全在 K 且次数 43 |
| `expand_minpolys.py` / `minpoly_{V,xA,s,m,n,lam}.{json,txt}` | 精确结式展开六个 43 次本原整系数极小多项式；`minpoly_all_summary.json` 汇总 |
| `verify_minpolys.py` / `minpoly_verify.json` | 独立验证六个多项式：本原、43 次、`m_y(P_y(t))≡0 mod Pt`、mod 163 不可约（42.1 s） |
| `check_r13.py` | 复核入口（9/9 PASS，约 65 s） |
| `resmod.py` / `scan_root_irred.py` / `scan_hits.json` | 模多项式、结式、DDF、早期扫描留痕 |
| `extract_lt_roots.py` / `lt_roots_*.json` / `find_deg1_roots.py` | R11 `vfield` 的线性支提取留痕 |
| `R_candidate.json` | 失败 CRT 候选（已证伪，仅留痕不引用） |

## 仍未完成

- 一般 κ 的 `κ_entry/κ_switch` 严格夹逼、混合段活动集符号分解、静态 KKT 非活跃世界 `fP−fD` 符号包围；
  ψ 级 `F_s≥ψ` 的 1.88e-5 缺口、ε0>1/32 与 D 下界；3 参顺序族参数空间 `(mA,nB,w)` 区间认证、立方体外负根隔离。
- （已闭合，2026-12-29 R15）：`m_V`、`m_xA`、`m_s`、`m_m`、`m_n`、`m_λ` 的 43 次显式系数已全部展开并通过 `verify_minpolys.py` 独立复核。