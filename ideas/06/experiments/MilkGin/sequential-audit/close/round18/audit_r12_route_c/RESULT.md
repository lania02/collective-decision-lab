# R18 子项：R12 路线(c) P0 可行域审计

**结论：旧 P0 在 `h=2/3` 不可行（违反量 `2/1023`）；旧证书有效区间只有 `[228/341,HHI30]`，缺少 `[2/3,228/341)`。**

- 旧谓词：`feasible_world_exact` 检查 `r_i−r_j−r_l+1≥0`，即 `r_i−r_j−r_l≥−1`；这只等于 `floor=3/5` 的固定域（`h=1` 的特殊情形），不是参数化 `D(h)`。
- 参数化条件：`r∈[0,1]^3` 且 `r_i−r_j−r_l≥−h`。对轨道世界 `(WH,TT,TT)`，所需最小 `h_req=max_i(r_j+r_l−r_i)=WH=228/341≈0.6686217`。
- 精确反例：`WH−2/3 = 228/341−2/3 = 2/1023≈0.001955`；在 `h=2/3` 处第一坐标约束 slack 为 `−2/1023`。
- 旧 L 复核：`cs.lower_bound_exact(P0, weights)` 复算得 `L=9717458856512807/155897174621652035`，与 R12 JSON 一致；`L/c=9717458856512807/31179434924330407≈0.311662442892`。
- 旧右段余量：用紧 `√105∈[256173769/25000000,1024695077/100000000]` 在 `HHI30` 上界处复核 `L/c−q_upper>0`，下界 `1.03284e-4`；旧右端数值本身成立，只覆盖范围从 `WH` 开始。

入口：`python close\round18\audit_r12_route_c\audit_r12_route_c.py` → 写 `audit_r12_route_c.json`，输出：

```text
R18 route-c audit: old_feasible=True requires h>=228/341; at h=2/3 violation=2/1023; P0 valid only [228/341,HHI30]
PASS
```

整条带修复见 `../piecewise_cover/RESULT.md`。