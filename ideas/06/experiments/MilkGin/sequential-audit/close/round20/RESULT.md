# R20：旧 `ivutil` 偶次幂缺陷修复与 R8–R12 历史证书重认证

日期：2026-12-30。方向 06 A 包（PR #18）。本轮由投票 V-20261230-02（3/3 投 A）选定。

## 结论

1. **缺陷已修复**：`close/round8/static_dual_analytic/ivutil.py` 的 `IV.__pow__` 对跨零偶次幂现按
   `vals=[lo^n, hi^n]`（偶数次且 `lo≤0≤hi` 时追加 0）取 min/max；`IV(-1,1)**2=[0,1]`、
   `IV(-2,1)**2=[0,4]`、`IV(-2,1)**4=[0,16]`，不再漏掉 0。16 项精确单元测试（含 `iev` 对
   `(x−1)^2` 在 `[−1,3]` 得 `[0,4]`、`(x^2−1)^2` 在 `[−2,2]` 得 `[0,9]`）全过。
2. **R8–R12 正式证书在修复后仍成立**（除 R12 一个诊断性 `switch_r12.json` 的 14 条包含标记外）：
   - R8：7 个 Krawczyk 点包含（其中 4 个区间包含）与 7 行 `cert_e` 区间松弛全部经固定 IV 重算不变；`check_r8.py` 回放 PASS。
   - R9：`check_r9.py --recompute` PASS（II 19 中心 + I 1 中心）；`coverage_r9.json` 全部 29 行重算：`inclusion`/`chamber`/`n_tie`/`n` 与精确 `L0` 零差异（仅 I 0.72 的浮点诊断 `min_slack` 因优化器末位差 3.0e-9）。
   - R10：`check_r10.py --recompute` PASS（3 段，4+4+19=27 中心）；4 个仅下界中心（h=0.70/0.75/0.80/0.81）重跑仍 `ok=True, preservation=False`，OPEN 口径不变。
   - R11：`check_r11.py --recompute` PASS（13+8+23=44 中心）；`switch_r11.json` 25×2 个入口细盒按存储有理根重验，包含标记 0 漂移（stored_true=15=computed_true）；h=0.8 仍为 LB-only OPEN。
   - R12：`check_r12.py --recompute` PASS（13+8+27=48 中心）；`switch_r12.json` 49×3 个入口细盒逐条重验，**14 条旧 `inclusion=true` 是偶次幂漏 0 造成的假阳性，已改 `false`**，其余 39 条仍为 `true`；面支 4 条重跑 0 差异。
3. **R12 入口数值口径更正**：`switch_r12.json` 的 `entry_bracket` 更新为
   `kkt_inc_first=1.7000`（原 1.6998）、`kkt_fine_inc_first=1.6975`（原 1.6973）、
   `kkt_vfine_inc_first=1.6965`（原 1.6965，但 true 条数由 23 降为 12）。`check_r12.py` 回放现打印
   “细 q 盒 r=0.0001 … 包含自 1.6975 起，极细 r=0.00005 自 1.6965 起”。R12 的 OPEN 结论与 R19 的
   逐盒严格切换点证书不受影响；R19 已独立绕开旧库。
4. **未决审计项关闭**：`forward.csv` C20、`PAPER`/`REVIEW`/`REPRODUCE` 等“旧 ivutil 影响的历史产物待重认证”条目可标为已闭合。探索性 `probe*.py` 产生的临时数值扫描不计入正式证书，未逐条重认证。

## R12 被改判的 14 条

| κ | 细盒 | 旧 inclusion | 修复后 |
|---|---|---|---|
| 1.6968 | kkt_vfine | true | false |
| 1.6973 | kkt_fine | true | false |
| 1.6973 | kkt_vfine | true | false |
| 1.6978 | kkt_vfine | true | false |
| 1.6983 | kkt_vfine | true | false |
| 1.6988 | kkt_vfine | true | false |
| 1.6993 | kkt_vfine | true | false |
| 1.6998 | kkt | true | false |
| 1.6998 | kkt_vfine | true | false |
| 1.7003 | kkt | true | false |
| 1.7003 | kkt_vfine | true | false |
| 1.7008 | kkt_vfine | true | false |
| 1.7013 | kkt_vfine | true | false |
| 1.7018 | kkt_vfine | true | false |

修正后 true 数：kkt 8、kkt_fine 19、kkt_vfine 12，合计 39（原 53）。`switch_r12.json` 的
`r20_ivutil_recert` 块保留了旧 true 总数、翻转列表与重验方法；其余字段未动。

## 入口与文件

| 路径 | 作用 |
|---|---|
| `close/round8/static_dual_analytic/ivutil.py` | `IV.__pow__` 修复（唯一改动的旧核心库） |
| `close/round12/static_dual_analytic/switch_r12.json` | 仅改 14 个 `inclusion`、`entry_bracket` 3 个首包含字段，新增 `r20_ivutil_recert` 块 |
| `close/round20/check_r20.py` | 一键检查，转调 `ivutil_audit/verify_r20.py`；实测 49.2 s，1/1 PASS |
| `close/round20/ivutil_audit/r20_core.py` | 单元测试 + R8/R11/R12 确定性重验 |
| `close/round20/ivutil_audit/recertify_r20.py` | 重写 `switch_r12.json` 标记并生成 `r20_certificate.json` |
| `close/round20/ivutil_audit/verify_r20.py` | 独立复核单元测试、R8/R11/R12、证书一致性 |
| `close/round20/ivutil_audit/r20_certificate.json` | R20 审计证书（8,126 bytes） |

## 复现命令与实测

```powershell
python close\round20\check_r20.py                         # R20 ivutil audit: PASS，约 49 s
python close\round8\static_dual_analytic\check_r8.py      # replay PASS
python close\round9\static_dual_analytic\check_r9.py --recompute
python close\round10\static_dual_analytic\check_r10.py --recompute
python close\round11\static_dual_analytic\check_r11.py --recompute
python close\round12\static_dual_analytic\check_r12.py --recompute
python close\round12\static_dual_analytic\check_r12.py    # replay 6 行，含更正后的 1.6975
```

- `check_r9.py --recompute`：PASS（II 19 中心 + I 1 中心，3 个 OPEN 保持不变）。
- `check_r10.py --recompute`：PASS（3 个闭合段 27 中心）。
- `check_r11.py --recompute`：PASS（3 个闭合段 44 中心；后台运行约 5 分钟量级）。
- `check_r12.py --recompute`：PASS（3 个闭合段 48 中心；后台运行约 5 分钟量级）。
- 说明：`--recompute` 的耗时主要用于逐中心 960 策略精确区间枚举；R20 的快速检查 `check_r20.py` 只做单元测试与存量根/半径的确定性重验，不重跑全量枚举。
- `python reproduce.py` 扩为 11 组后本机实测 **All 11 checks passed in 189.4 s**（R19 组 27.2 s，R20 组 48.1 s）；材料包 `runs/06-review-r20.zip`（774 文件 + `SHA256SUMS`，约 5.49 MB）空目录解包 774/774 SHA 通过，包内 `reproduce.py` **11/11 PASS（192.1 s）**。