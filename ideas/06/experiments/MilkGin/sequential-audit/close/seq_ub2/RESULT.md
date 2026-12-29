# 顺序两次审计 V_seq 收紧证书结果（seq_ub2）

## 策略（对称 2 参族，有理参数，v=0）
- leaf A（x1=1, 复审同类, x2=0）：MAJ m=369/10000，J_j=J_l=9631/20000
- leaf B（x1=0, 审另一类, x2=0）：MAJ n=11963/20000，J_third=8037/20000
- 其余叶节点：x2=1 → J_i / J_c2；根 1/3 均匀；x1=0 时另两类各 1/2
- 浮点 sup（D，网格+SLSQP）≈ 0.082622689；浮点 sup（整立方体）≈ 0.082622689（最大值点在 D 内）

## 证书数值
| 量 | 有理值 | 浮点 |
|---|---|---|
| 下界 L（14 个对偶世界，权重和=1，均在 D 内） | 64548918461672034550853187/781250000000000000000000000 | 0.08262261563 |
| 上界 U（D，Bernstein B&B） | 29239958029/353894400000 | 0.08262339847 |
| 整立方体上界 U_cube（无域剪枝 B&B） | 4873395833/58982400000 | 0.08262457670 |

- 间隙 U−L = 7.83e-7（≤1e-6）；U_cube−L = 1.961e-6（≤2e-6）
- B&B 盒子数：D=1035，整立方体=913；单次核验 15.8s
- 对偶支撑：LP value 0.08262262004，14 个正权重世界（marginals 取反），精确 L′−LP = −4.41e-9

## 复算命令
```
& python DIR\seq\certify_seq.py
```
DIR = ideas\06\experiments\MilkGin\sequential-audit
输出 ALL PASS（标准库+Fraction，无 scipy/sympy）。

## 改动文件
- seq\cert_seq.json：新策略、新 L、U、upper_cube
- seq\certify_seq.py：verify_upper 增加 cube 开关；main 核验 upper_cube
- seq\make_cert.py：从 lower_cand2.json 生成证书，跑 D 与整立方体两次 B&B
- seq\lower_cand2.json：14 世界/权重/精确 value（分母 10^7 有理化）

## 未闭合项
- 本阶段策略仅取 2 参对称族（leaf B 的 J_c2 权重 v=0）；3 参族后续已在 `close/stat_cert3/` 做有理化证书（sup ≤ 0.0826226687）。
- 未做驻点解析唯一性认证（区间 Newton/Krawczyk + Hessian 负定）；全局上界完全依赖 Bernstein B&B。
- certify 的 depth 字段未累计（显示 0），仅盒子数有效。
