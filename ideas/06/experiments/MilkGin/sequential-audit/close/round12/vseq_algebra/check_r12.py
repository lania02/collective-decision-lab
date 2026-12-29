# -*- coding: utf-8 -*-
"""R12 复核：读 vseq_r12.json，复算廉价严格见证（K/QQ(t)[V]、g48 二元因子、T163 SDF），
核验 f 不可约记录、模 p 归属记录与次数界；全部通过 exit 0。

不复算 84s 的 QQ 二元因子表、34s 的 L_t h1 gcd 与 28s 的 R1p DDA（由主流程落盘，json 内核验）。
复算：python check_r12.py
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

j = json.load(open(os.path.join(_HERE, "vseq_r12.json"), encoding="utf-8"))
checks = []

def ck(name, ok, detail=""):
    checks.append((name, bool(ok), detail))
    print(f"{'OK ' if ok else 'FAIL'} {name} {detail}", flush=True)

t, V, xA = sp.symbols("t V xA")

# 1. 基线
ck("K 次数 101/6", j["baseline"]["K_deg_t"] == 101 and j["baseline"]["K_deg_V"] == 6,
   f"{j['baseline']['K_deg_t']}/{j['baseline']['K_deg_V']}")
ck("K(HP) 近零", j["baseline"]["K_eval_hp"] < 1e-80, f"{j['baseline']['K_eval_hp']:.3e}")

# 2. 复算 K/QQ(t)[V] 因子表
Ktxt = open(os.path.join(_R10, "K_expr.txt"), encoding="utf-8").read().splitlines()[1]
Kexpr = sp.sympify(Ktxt)
Ft = QQ.frac_field(t)
Pk = sp.Poly(Kexpr, V, domain=Ft)
ff = sp.factor_list(Pk.as_expr(), domain=Ft)
k_factors = [(int(sp.Poly(g.as_expr(), V).degree()), int(m)) for g, m in ff[1]]
ck("K/QQ(t)[V] 因子 [(6,1)]", k_factors == [(6, 1)], str(k_factors))
ck("json K 因子一致", [list(x) for x in k_factors] == j["strict"]["K_over_QQt"]["factors"],
   str(j["strict"]["K_over_QQt"]["factors"]))

# 3. f 不可约记录
f = j["strict"]["f_factor"]
ck("f deg_t=39 deg_V=6", f["deg_t"] == 39 and f["deg_V"] == 6, str((f["deg_t"], f["deg_V"])))
ck("f/QQ(t)[V] 单因子 6", f["QQt_factors"] == [[6, 1]], str(f["QQt_factors"]))
ck("f 不可约记录为真", f["irreducible_over_QQt"] is True, "")
jr10 = json.load(open(os.path.join(_R10, "vseq_r10.json"), encoding="utf-8"))
f10 = [r for r in jr10["v_elim"]["K_QQ_factors"] if r["deg_V"] > 0][0]
ck("f 与 R10 V 承载因子一致", (f10["deg_t"], f10["deg_V"], f10["bytes"]) ==
   (f["deg_t"], f["deg_V"], f["bytes"]), str(f10))

# 4. g48 二元因子复算
g48txt = open(os.path.join(_R9, "xA48_bivariate.txt"), encoding="utf-8").read().splitlines()[1]
g48 = sp.sympify(g48txt)
ffg = sp.factor_list(g48, domain=sp.QQ)
g_factors = [(int(sp.Poly(g2, xA).degree()), int(sp.Poly(g2, xA, t).degree(t)), int(m2))
             for g2, m2 in ffg[1]]
ck("g48 二元因子 [(48,33,1)]", g_factors == [(48, 33, 1)], str(g_factors))
ck("json g48 因子一致", [list(x) for x in g_factors] == j["xA_side"]["g48"]["QQ_factors"],
   str(j["xA_side"]["g48"]["QQ_factors"]))
ck("g48 HP 残差 <1e-80", j["xA_side"]["g48"]["resid_100digit"] < 1e-80,
   f"{j['xA_side']['g48']['resid_100digit']:.3e}")

# 5. T163 SDF 复算
p = 163
desc = [int(x) for x in open(os.path.join(_R10, "T_p163_coeffs_desc.txt"), encoding="utf-8").read().split()]
fT = mpmod.mmod(list(reversed(desc)), p)
sdf = mpmod.distinct_degree(fT, p)
groups = sorted(k for k, _ in sdf)
ck("T163 SDF 组 43/172", groups == [43, 172], str([(k, len(g) - 1) for k, g in sdf]))
ck("T163 次数 258", len(fT) - 1 == 258, f"deg={len(fT)-1}")

# 6. 模 p 归属记录
m = j["modp_163"]
ck("L_t h1=2", m["h1_deg"] == 2 and m["linear_roots"] == 2, str((m["h1_deg"], m["linear_roots"])))
att = m["attribution"]
ck("归属两支", len(att) == 2, str(len(att)))
ck("两支轨道次数 43", all(a["orbit_deg"] == 43 for a in att), str([a["orbit_deg"] for a in att]))
ck("两支均整除 43 组 (gcd 43)", all(a["gcd_T43_deg"] == 43 for a in att),
   str([a["gcd_T43_deg"] for a in att]))
ck("轨道系数均在 F_p", all(a["coeffs_in_Fp"] for a in att), "")
ck("R1p(β,s) h1=2", m["R1p_beta_s"]["dda_h1"] == 2, str(m["R1p_beta_s"]))
fs = m["f43_split"]
ck("g1·g2 恰为 f43", fs["product_equals_f43"] is True, "")
ck("两支轨道互异 (gcd 0)", fs["gcd_g1_g2_deg"] == 0, str(fs["gcd_g1_g2_deg"]))

# 7. 次数界
b = j["degree_bounds"]
ck("deg V 上界 258", b["upper_degree_V"] == 258, str(b["upper_degree_V"]))
ck("f 不可约标志", b["f_irreducible_over_QQt"] is True, "")
ck("可能次数因数表", b["possible_divisors_of_258"] == [2, 3, 6, 86, 129, 258],
   str(b["possible_divisors_of_258"]))

# 8. 多素数记录
mp_ = j["multiprime"]["T_p"]
ck("p=163 T_V=258", mp_["163"]["deg_V"] == 258, str(mp_["163"]["deg_V"]))
ck("p=421 T_V=258", mp_["421"]["deg_V"] == 258, str(mp_["421"]["deg_V"]))
ck("p=421 SDF 43/86/129", mp_["421"]["sdf"] == [43, 86, 129], str(mp_["421"]["sdf"]))

# 9. 依赖记录
ck("gmpy2 缺失", j["environment"]["gmpy2"] == "absent", j["environment"]["gmpy2"])
ck("python-flint 缺失", j["environment"]["python_flint"] == "absent", j["environment"]["python_flint"])

fails = [n for n, ok, _ in checks if not ok]
print("\n" + ("全部通过" if not fails else f"失败项: {fails}"))
sys.exit(1 if fails else 0)
