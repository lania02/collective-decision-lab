# -*- coding: utf-8 -*-
"""R11 复核：读 vseq_r11.json，复算廉价严格见证（K/QQ(t)[V]、g48 二元因子、T163 SDF），
核验次数界与 mod-p DDA 记录；全部通过 exit 0。
不复算 169s 的 Ls 二元分解（其因子表由主流程落盘，json 内核验）。
复算：python check_r11.py
"""
import os, sys, json
import sympy as sp
from sympy.polys.domains import QQ

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R9 = os.path.join(_EXP, "close", "round9", "vseq_algebra")
_R10 = os.path.join(_EXP, "close", "round10", "vseq_algebra")
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
import modpoly as mpmod

j = json.load(open(os.path.join(_HERE, "vseq_r11.json"), encoding="utf-8"))
checks = []

def ck(name, ok, detail=""):
    checks.append((name, bool(ok), detail))
    print(f"{'OK ' if ok else 'FAIL'} {name} {detail}", flush=True)

t, V, xA = sp.symbols("t V xA")

# 1. K over QQ(t)[V]：复算因子表
Ktxt = open(os.path.join(_R10, "K_expr.txt"), encoding="utf-8").read().splitlines()[1]
Kexpr = sp.sympify(Ktxt)
Ft = QQ.frac_field(t)
Pk = sp.Poly(Kexpr, V, domain=Ft)
ff = sp.factor_list(Pk.as_expr(), domain=Ft)
k_factors = [(int(sp.Poly(g.as_expr(), V).degree()), int(m)) for g, m in ff[1]]
ck("K/QQ(t)[V] 因子 [(6,1)]", k_factors == [(6, 1)], str(k_factors))
ck("K 无 V-线性因子", not any(d == 1 for d, _ in k_factors),
   str(j["strict"]["K_over_QQt"]["verdict"]))
ck("json K 因子一致", [list(x) for x in k_factors] == j["strict"]["K_over_QQt"]["factors"],
   str(j["strict"]["K_over_QQt"]["factors"]))

# 2. Ls 因子表（json 核验）：V-承载因子无 deg_V=1
ls = j["strict"]["Ls_over_QQs"]
vb = ls["V_bearing"]
ck("Ls 有 V-承载因子", len(vb) >= 1, str(vb))
ck("Ls 无 V-线性因子", not any(r["deg_V"] == 1 for r in vb), str(ls["verdict"]))
ck("Ls V-承载因子 deg_V=9", all(r["deg_V"] == 9 for r in vb), str(vb))

# 3. g48 二元因子复算
g48txt = open(os.path.join(_R9, "xA48_bivariate.txt"), encoding="utf-8").read().splitlines()[1]
g48 = sp.sympify(g48txt)
ffg = sp.factor_list(g48, domain=sp.QQ)
g_factors = [(int(sp.Poly(g.as_expr(), xA, t).degree(xA)),
              int(sp.Poly(g.as_expr(), xA, t).degree(t)), int(m)) for g, m in ffg[1]]
ck("g48 二元因子 [(48,33,1)]", g_factors == [(48, 33, 1)], str(g_factors))
ck("g48 无 xA-线性因子", not any(a == 1 for a, _, _ in g_factors),
   str(j["strict"]["g48_over_QQt"]["verdict"]))

# 4. mod-p DDA 记录
md = j["modp_dda"]
ck("L_t h_1=2", md["t_side"]["h1_deg"] == 2, str(md["t_side"]))
ck("L_s h_1=1", md["s_side"]["h1_deg"] == 1, str(md["s_side"]))
ck("DDA 扩域次数 43", md["t_side"]["ext_deg"] == 43 and md["s_side"]["ext_deg"] == 43,
   f"{md['t_side']['ext_deg']}/{md['s_side']['ext_deg']}")

# 5. 次数界
b = j["degree_bounds"]
ck("deg V 上界 258", b["upper_degree_V"] == 258, str(b["upper_degree_V"]))
ck("V∉Q(t*) 记录", b["V_notin_Qt"] is True, "")
ck("V∉Q(s*) 记录", b["V_notin_Qs"] is True, "")

# 6. T163 SDF 复算（沿用 R10 落盘系数）
p = 163
desc = [int(x) for x in open(os.path.join(_R10, "T_p163_coeffs_desc.txt"), encoding="utf-8").read().split()]
f = mpmod.mmod(list(reversed(desc)), p)
sdf = mpmod.distinct_degree(f, p)
groups = sorted(k for k, _ in sdf)
ck("T163 SDF 组 43/172", groups == [43, 172], str([(k, len(g) - 1) for k, g in sdf]))
ck("T163 次数 258", len(f) - 1 == 258, f"deg={len(f)-1}")

# 7. 基线残差量级
ck("K(HP) 近零", j["baseline"]["K_eval_hp"] < 1e-80, f"{j['baseline']['K_eval_hp']:.3e}")
ck("g48 HP 残差 <1e-80", j["baseline"]["g48"]["resid_100digit"] < 1e-80,
   f"{j['baseline']['g48']['resid_100digit']:.3e}")

fails = [n for n, ok, _ in checks if not ok]
print("\n" + ("全部通过" if not fails else f"失败项: {fails}"))
sys.exit(1 if fails else 0)
