# R10 汇总：静态窗口收紧、一般 κ 对偶分段、V 序列次数界、ε0 先验窗

状态：R10 严格证书与探针，已随 R5–R14 并入 PR #18，等待维护者合并（见 `PAPER.md` v7）。四条线入口均实测 exit 0（本机，`OMP_NUM_THREADS=4`）。

## 结论总表

| 方向 | R10 严格新结果 | 状态 | 入口（各子目录内） |
|---|---|---|---|
| 静态 ψ 窗口 | 1.669 margin 加厚 3.84e-7→5.16e-7（三阶 Taylor 包络，882 分裂）；新点 1.6685 STRICT（margin 4.00e-6）、1.668 / 1.6675 BORDERLINE（7.80e-8 / 9.08e-9）；**严格括号 [5/3, 1.6685]**，含 BORDERLINE 数值下探 1.6675 | [已证] 5 PASS / 1 OPEN（`check_r10.py`，98.1s） | `static_window/check_r10.py` |
| 静态交叉点 | ansatz A/B 一元化；等式点 h=2/3, t=1/3, wd=1/3, wp=0 满足 f=25/81=ψ、f_t=0；第三条 KKT 消元得 P3(h)、P6(h)（近窗无根，等式点在权重边界 wp=0） | [未闭合] 无 h 单变量极小多项式/Sturm 区间 | `static_window/r10_kkt.py` |
| 一般 κ 静态对偶 | 严格闭合 3 段共 27 中心（dh=0.005，tier B，overlap）：**I 档 [1.71,1.74]**（4 中心，L0_min=0.35100，最薄 slack +0.001952）；**过渡 [1.76,1.79]**（4 中心，18 紧策略，活动集唯一性未证单列）；**II 档 [1.82,2.00]**（19 中心，L0_min=0.42495，最薄 slack +0.001535）；regret 下界 0.07020/0.07820/0.08499 | [已证] PASS，`check_r10.py` replay 0.2s exit 0；`--recompute` 由执行子代理实测 exit 0 | `static_dual_analytic/check_r10.py` |
| κ_entry / κ_switch | κ_entry 数值括号 (1.695, 1.696)；≥1.697 证书 q>0，≤1.695 绕 0 跨档，1.696 未决。κ_switch：纯 I 至 1.7575，混合段 [1.7600,1.7950]（18/9 摆动），纯 II 自 1.7975 | [未闭合] | 同上 |
| V_seq(2) 代数 | Pt*/Ps* 43 次不可约复核；`K` QQ 因子分解唯一含 V 因子 **(deg_t 39, deg_V 6, 残差 1.73e-100)**；K(HP)=3.068e-92；p=163 非退化，T=Res_t(Pt,K) mod 163 次数 **258**（SDF 43/172）；**严格次数界 deg(V*)≤258=43·6**；g48（deg_xA 48 / deg_t 33）QQ 不可约、HP 残差 2.320e-105 | V 极小多项式 [未闭合]；次数界 [已证]（`check_r10.py` 23.8s exit 0） | `vseq_algebra/check_r10.py` |
| ε0 先验窗外扩 | 主证书 **ε0=1/32**（现有 R6 轨道先验窗内最大单位分数）：D_U=19/192，L_M=1751/3072，L_uv=829/3072，α*=1048576√105/18555507≈0.579058，**c_proof=18350080/166999563≈0.109881>0.1**，margin_A=0.220042，margin_B=1.545375，先验覆盖=True | [已证] ALL PASS（`check_r10_tight.py` 21.4s exit 0） | `kstar_struct/check_r10_tight.py` |
| ε0 突破 1/30 | 1/31、1/30、1/25 的局部 B&B 均闭合（L_uv 仍 829/3072），但 h_q+ε0>2/3 出 R6 静态先验窗 `[6021/10000, 2/3]`，结论链不闭合；1/20 M 槽 (4h−1)/3 结构界已 0.5813>0.57 | [未闭合] 受静态先验窗限制；解析天花板 ε0≤2/3−h_q=(11−√105)/24≈0.031377 | 同上 |

## 剩余缺口

1. 静态窗口：1.668 / 1.6675 仅 BORDERLINE；5/3 为等式点（sup=ψ），严格上界不可能；交叉点边界 KKT 互补联合消元与 Sturm 隔离未完成；无 R9 六支撑族之外新支。
2. 静态对偶：II 未到 1.80；[1.70,1.71)、[1.74,1.76)、[1.79,1.82) 空档；h=0.70、0.75、0.80、0.81 中心 slack 为负；κ_entry / κ_switch 未严格夹逼；闭合段 L 全程 < ψ（L0/ψ 0.94→0.69），L 为合法对偶下界不追 ψ，未给 L 对 F_s 的连续上界。
3. V_seq(2)：V 极小多项式未取得；未缺 V*→F_p 剩余映射，未做 CRT 重构；QQ Res_t(Pt,K) 仍视为爆炸；xA 降模 Res_t 超时（>7min）未返回；LLL 扫描 d=1..8 无小次数关系（旁证）。
4. ε0：先验窗内已到 1/32；1/31 以上需新的多世界有理先验族 + Fraction 精确枚举，现有轨道先验在 h>2/3 无法认证 F_s≥ψ。

## 复算命令（实验根目录，`$env:OMP_NUM_THREADS=4`，`python` 3.12）

```powershell
python close\round10\static_window\check_r10.py
python close\round10\static_window\r10_kkt.py
python close\round10\static_dual_analytic\check_r10.py
python close\round10\static_dual_analytic\check_r10.py --recompute
python close\round10\vseq_algebra\check_r10.py
python close\round10\kstar_struct\check_r10_tight.py
```

实测（本机）：`static_window\check_r10.py` 98.1s exit 0（PASS=5 OPEN=1）；`static_dual_analytic\check_r10.py` replay 0.2s exit 0；`vseq_algebra\check_r10.py` 23.8s exit 0；`kstar_struct\check_r10_tight.py` 21.4s exit 0（ALL PASS）。各子目录另有 `RESULT.md` 记录细节、失败路线与文件清单。