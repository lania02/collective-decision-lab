# R13–R15 汇总：V_seq(2) 的全 K 闭合、精确次数与六个 43 次极小多项式（close/round13/）

状态：严格证书，已随 R5–R15 并入 PR #18，等待维护者合并；未删除任何旧文件。主稿已同步到 `PAPER.md` v7、`CONCLUSION.md` v7、`REPORT.md`、`REPRODUCE.md`。

## 核心结论

**[已证，R13+R14]**
\[
V^*=R(t^*)\in K:=\mathbb Q(t^*),\quad \deg(V^*)=43,
\]
且 R14 进一步证明六变量 KKT 根的全部坐标
\[
x_A^*=X_A(t^*),\quad s^*=S(t^*),\quad m^*=M(t^*),\quad n^*=N(t^*),\quad \lambda^*=\Lambda(t^*)
\]
都属于同一个 43 次域 `K=Q(t*)`，且
\[
\mathbb Q(t^*)=\mathbb Q(s^*)=\mathbb Q(x_A^*)=\mathbb Q(m^*)=\mathbb Q(n^*)=\mathbb Q(\lambda^*)
=\mathbb Q(V^*)=K,
\]
六坐标代数次数全为 **43**。因此 R11 的三条非成员结论 `V*∉Q(t*)`、`V*∉Q(s*)`、`xA*∉Q(t*)` **全部被反例推翻**。

在 `K=Q[t]/(Pt)` 上：
\[
f(t,V)=(V-R(t))\,Q(t,V),\qquad \deg_V Q=5,\quad Q \text{ 在 }K\text{ 上不可约},
\]
即 `f(t*,V)` 恰为一次 × 五次（1+5）分解；R15 进一步把
`m_V(V)=Norm_{K/Q}(V-R(t))`、`m_xA(X)=Norm_{K/Q}(X-X_A(t))` 等六个 43 次极小多项式
显式展开为本原整系数多项式，逐项满足 `m_y(P_y(t))≡0 mod Pt` 且 mod 163 不可约。

## 关键证书（`vseq_algebra/`）

| 文件 | 内容 | 实测 |
|---|---|---|
| `hensel_lift.py` / `R_hensel.json` | p=421 p-adic Hensel 提升 2400 位，重构 43 项 `R(t)` | 6.4 s（历史） |
| `verify_R.py` / `verify_R.json` | `f(t,R(t))≡0 mod Pt` 精确 QQ 符号验证 | 0.89 s，`is_zero=True` |
| `cert_kkt_root.py` / `kkt_root_cert.json` | R7 六变量 KKT 方程组半径 `10^-25` 的 Fraction Krawczyk 证书，`K(X)⊂int(X)`，最大 K 宽度 `2.22e-40` | 0.23 s |
| `cert_R_identify.py` / `R_identity_cert.json` | `V*` 与 `R(t*)` 同处小盒，`∂f/∂V∈[465.2317,465.2381]>0` ⇒ 唯一根，`V*=R(t*)` | 0.33 s |
| `cert_q5_irreducible.py` / `q5_irreducible_cert.json` | 在 K 上精确除尽；`Q(70,V)` mod 401 五次不可约（系数 `[165,163,20,253,350,143]`） | 0.87 s |
| `s_hensel_lift.py` / `S_hensel.json` | p=421 Hensel 提升 2400 位，重构 43 项 `S(t)` | 7.0 s（历史） |
| `verify_S.py` / `verify_S.json` | `R1p(t,S(t))≡0 mod Pt` 精确验证；`S(t*)` 与 30 位 `s*` 差 `−1.971e-31` | 0.83 s，`is_zero=True` |
| `cert_S_identify.py` / `S_identity_cert.json` | `∂R1p/∂s∈[−2.6826849635,−2.6826848805]<0` 唯一化，证 `S(t*)=s*` | 0.30 s |
| `kkt_field_construct.py` / `kkt_field.json` | 构造 `XA,S,M,N,Λ` 的 K 场表达式并核验六 KKT 方程 | 82.4 s（重建） |
| `verify_kkt_field.py` / `verify_kkt_field.json` | 独立验证六 KKT 方程 mod Pt 全为 0；五个多项式均 42 次非零 | 8.1–9.2 s |
| `cert_kkt_field_identify.py` / `kkt_field_identify_cert.json` | 半径 `10^-3` 大盒唯一性 + 精确区间包含，证六坐标全在 K | 0.32 s |
| `expand_minpolys.py` / `minpoly_*.json,txt` | 精确结式展开六个 43 次本原整系数极小多项式 | 151 s（6 进程） |
| `verify_minpolys.py` / `minpoly_verify.json` | 独立验证六个极小多项式：本原、43 次、精确消失、mod 163 不可约 | 42.1 s，`all_pass=True` |
| `check_r13.py` | 依次重跑上述 9 步证书并校验 json | **9/9 PASS，总 64.90 s** |

## 更正旧结论

- R11 的 `V*∉Q(t*)` 结论**撤回**；R13 显式构造 `R(t)` 给出反例（特化降次逻辑错误）。
- R11 的 `V*∉Q(s*)` 与 `xA*∉Q(t*)` 原证明同源错误且结论**已被 R14 反例推翻**：`Q(s*)=Q(t*)=K` 且 `V*=R(t*)∈Q(s*)`，`xA*=XA(t*)∈K` 且 `deg(xA*)=43`。
- R11/R12 的 `deg(V*)≤258` 上界被精确值 **43** 取代；`T163` 的 258 次因子记录保留为历史。
- `xA` 侧 `Res_s(H,F19)` 48 次二元因子不再构成缺口；`xA*=XA(t*)` 已闭合，其 43 次极小多项式已由 R15 显式展开并通过 `verify_minpolys.py` 复核。
- R13/R14 已同步勘误到 `close/round11/vseq_algebra/RESULT.md`、`close/round12/vseq_algebra/RESULT.md`、`close/round12/RESULT.md`、`close/round11/RESULT.md` 及主稿各文件。

## 仍未闭合

- 一般 κ 切换点 `κ_entry/κ_switch`、混合段活动集符号分解、静态 KKT 非活跃世界 `fP−fD` 符号包围；ψ 级 `F_s≥ψ` 的 1.88e-5 缺口、ε0>1/32 与 D 下界；3 参顺序族参数空间 `(mA,nB,w)` 区间认证、立方体外负根隔离。
- （已闭合，R15）六个 43 次极小多项式的显式系数展开与不可约性见证。详见 `vseq_algebra/RESULT.md`。