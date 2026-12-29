# V_static 极小多项式结果

## 结论
- V* ≈ 0.0957432390604231；极小多项式 **m_V(t) ∈ Z[t]，次数 d = 9**，本原（内容 gcd=1），首项为正。系数文件：`minpoly_V.txt`（低次→高次，每行一个整数）。
- 系数（高→低）：`[28025208984375, 26710446093750, 9704641640625, 1522983515625, 56266115625, -10278275625, -1135488000, -56663200, -1552640, -20736]`，即 28025208984375 t^9 + … − 1552640 t − 20736。

## 消元次数链（精确 Fraction / sympy QQ）
1. P=A_u B−A B_u（deg_u 4/deg_q 6），Q=A_q B−A B_q（deg_u 5/deg_q 3）。R(q)=Res_u(P,Q) **deg 40**（`R_q.json`）。
2. 剥边界因子 (1−q)^15(1−2q)^8，得 R1 **deg 17**（`R_residual.json`）；Q 上分解 R1=g8(deg8)·g9(deg9)，高精密求值定位 q* 为 g9 根。
3. H=V·B−A；S(q,V)=Res_u(P,H)（deg_q 30/deg_V 4）；T(V)=Res_q(g9,S) **deg 36**，分解为 **m_V(deg9)·m27(deg27)**；9 次因子在 V* 近零（m27 在 V* ≈ 5.747E+29）。`m_V | T` 整除性已精确验证。

## 不可约性证明
- m_V 本原；若 Q 上可约，由 Gauss 引理存在整系数本原因子，模 p（p∤首项）约化后必为非平凡模 p 分解。
- mod 7：首项 ≡1，因子次数表 **[9]**（单个 9 次，不可约）；mod 19：首项 ≡12，因子次数表 **[9]**（不可约）。两素数上均不可约 ⇒ m_V 在 Q 上不可约，为 V* 极小多项式，次数 9 不能再小。

## 交叉验证（1500 位 Decimal，`hp1500.txt`）
- |m_V(V*)| = **1.260E-1493**（Horner，<1E-500）；|P(u*,q*)|≈4.16E-1499，|Q(u*,q*)|≈1.62E-1499，A/B≈0.095743239060423。
- 附录：q* 极小多项式 g9（deg9，|g9(q*)|=1.600E-1496）；u* 极小多项式（deg9，|f(u*)|=1.000E-1498）；系数见 `minpoly_uq.json`，次数与 V* 相同。

## 复算命令（目录 `DIR\close\minpoly`，Python 3.12）
```
step5_hp.py → step1_resid_q.py → step3_strip.py → step8_factor_r1.py
step9_resultant_V.py → step10_pick_V.py → step11_appendix_verify.py → verify_all.py
```
解释器：`python`。

## 未闭合项
- 无阻塞项。u*/q* 因子归属由高精密残差在候选因子间定位；其不可约性来自 sympy QQ `factor_list` 输出，未另做 mod-p 复核。
