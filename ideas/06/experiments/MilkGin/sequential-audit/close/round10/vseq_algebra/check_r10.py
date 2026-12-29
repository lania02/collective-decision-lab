# -*- coding: utf-8 -*-
"""R10 复核：读取 vseq_r10.json 与落盘多项式，核验关键不变量；exit 0 表示复核通过。
不重算 319s 的模 p 最终结式；T mod 163 因子分解由落盘系数廉价复算。
复算：python check_r10.py
"""
import os, sys, json
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
import modpoly as mpmod

j = json.load(open(os.path.join(_HERE, "vseq_r10.json"), encoding="utf-8"))
checks = []

def ck(name, ok, detail=""):
    checks.append((name, bool(ok), detail))
    print(f"{'OK ' if ok else 'FAIL'} {name} {detail}", flush=True)

# 1. Pt/Ps 复核：QQ 单因子 43、平方无因子、残差量级、见证素数
for v in ("t", "s"):
    a = j["audit"][v]
    ck(f"{v} QQ 单因子 43", a["QQ_factors"] == [[43, 1]], str(a["QQ_factors"]))
    ck(f"{v} 平方无因子", a["squarefree"], f"gcd_deg={a['squarefree_gcd_deg']}")
    ck(f"{v} HP 残差 <1e-80", a["resid_hp"] < 1e-80, f"{a['resid_hp']:.3e}")
    ck(f"{v} 隔离区间 Sturm=1", a["isolate_sturm_count"] == 1, str(a["isolate_interval"]))
    ck(f"{v} mod-p 见证 ≥2", len(j["modp_scan"][v]) >= 2,
       str(j["modp_scan"][v]))

# 2. K 关系多项式：deg_t 101 / deg_V 6，HP 近零
K = j["symbolic"]["K"]
ck("K deg_t=101", K["deg_t"] == 101, str(K["deg_t"]))
ck("K deg_V=6", K["deg_V"] == 6, str(K["deg_V"]))
ck("K(HP) 近零", j["symbolic"]["K_eval_hp"] < 1e-80, f"{j['symbolic']['K_eval_hp']:.3e}")

# 3. K QQ 因子：唯一含 V 的因子 deg_V=6，其余为 t-only 伪因子
kf = j["v_elim"]["K_QQ_factors"]
vbear = [r for r in kf if r["deg_V"] == 6]
ck("K 唯一含 V 因子", len(vbear) == 1, f"n={len(vbear)}")
ck("含 V 因子 deg_t=39", vbear[0]["deg_t"] == 39 and vbear[0]["resid_hp"] < 1e-90,
   f"deg_t={vbear[0]['deg_t']} resid={vbear[0]['resid_hp']:.3e}")

# 4. T mod 163 落盘系数复算 SDF
p = 163
desc = [int(x) for x in open(os.path.join(_HERE, f"T_p{p}_coeffs_desc.txt"), encoding="utf-8").read().split()]
asc = mpmod.mmod(list(reversed(desc)), p)
ck("T163 次数 258", len(asc)-1 == 258, f"deg={len(asc)-1}")
sdf = mpmod.distinct_degree(asc, p)
groups = [(k, len(g)-1) for k, g in sdf]
ck("T163 SDF 组 43/172", sorted(k for k, _ in groups) == [43, 172], str(groups))
t163 = j["v_elim"]["T_modp"]["163"]
ck("T163 json 次数 258", t163["deg_V"] == 258, str(t163["deg_V"]))

# 5. xA 48 因子复核
g = j["xA_side"]["g48"]
ck("g48 deg_xA=48", g["deg_xA"] == 48, str(g["deg_xA"]))
ck("g48 deg_t=33", g["deg_t"] == 33, str(g["deg_t"]))
ck("g48 HP 残差 <1e-80", g["resid_100digit"] < 1e-80, f"{g['resid_100digit']:.3e}")
ck("g48 QQ 不可约 48", j["xA_side"]["g48_QQ_factors"] == [[48, 1]],
   str(j["xA_side"]["g48_QQ_factors"]))

# 6. 次数界一致
b = j["degree_bounds"]
ck("deg V 上界 258", b["upper_degree_V"] == 258, str(b["upper_degree_V"]))

fails = [n for n, ok, _ in checks if not ok]
print("\n" + ("全部通过" if not fails else f"失败项: {fails}"))
sys.exit(1 if fails else 0)
