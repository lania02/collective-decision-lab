# R17 审计：R12 48 中心覆盖与 Krawczyk 口径

## 结论

- `coverage_r12.json` 的 48 个中心（I 21 + II 27）满足 `chamber=True`、`lb_ok=True`、`slack_ok=True`、`preservation=True`、`inclusion=True`。
- 48 个闭盒中心 `h - dh, h + dh` 精确并集连续，覆盖 `[279/400, 201/200]`，包含目标 `[7/10, 1]`。
- 精确 `L0_min = 20208802740800507038286848700376524280951257761210549748781514241439393276536610144620049392561360356230090013/58540128822916700451621035145984374687810585390075628525808178581083092161433900410758140634426367744671744000 ≈ 0.345212816356`；`L1_max ≈ 0.476783371081 < ψ`。

## Krawczyk 口径更正

旧 `rigid.krawczyk` 的残差 `g0` 在中心 `h0` 取点，`Jiv` 使用 `h_iv` 只是保守包络；它证明的是**中心点 `h0`** 处的 KKT 根存在性，不是整个 `h_iv` 上的逐参数根存在性。连续段下界无需后者：每个中心的 `chamber_check(x0, radius, h_iv)` 保证固定可行先验 `x0` 在整个盒可行，`enumerate_E_centered(x0, radius, h_iv)` 给出所有策略的区间下界。故 R12 连续覆盖结论有效，措辞应由“区间 Krawczyk 覆盖”更正为“中心点 Krawczyk + 固定先验腔室检查 + 960 策略区间枚举”。

## 复算

```powershell
python close\round17\audit_r12\audit_r12.py
# centers=48 boxes=[279/400,201/200] overlap=True
# L0_min=... L1_max=...
# PASS
```