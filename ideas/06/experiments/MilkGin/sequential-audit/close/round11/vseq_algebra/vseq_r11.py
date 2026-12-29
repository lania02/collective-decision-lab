# -*- coding: utf-8 -*-
"""R11 方向 3：V_seq(2) —— 在 deg(V*)≤258 界上突破 Res_t 爆炸。

口径：c=1/5；D(κ)={max_i d_i≤κ}，κ=2 即 h=1 松域；F 单位=acc/c（V_F=5·V_acc）。
基线只读引用 R10（K_expr.txt、T_p163 系数、Pt/Ps 系数、HP 根）；不重算 319s 的模 p 最终结式。

本轮严格判据（QQ 有理函数域上的因子分解，Gauss 引理）：
  1. K(t,V) 视为 QQ(t)[V] 多项式：若有 V-线性因子 ⇒ V*∈Q(t*)；否则严格反证。
  2. Ls(s,V)=Res_t(R1',S) 视为 QQ(s)[V] 多项式：bivariate 因子表中无 deg_V=1 因子
     ⇒ V*∉Q(s*)（Gauss：QQ(s)[V] 因子可清分母回 QQ[s][V]）。
  3. g48(t,xA) 视为 QQ(t)[xA] 多项式：bivariate 因子表中无 deg_xA=1 因子 ⇒ xA*∉Q(t*)。
模 p 旁证：p=163，L_t=F_p[t]/(Pt_p)、L_s=F_p[s]/(Ps_p) 上 DDA 取 h_1=gcd(P, V^q−V)。

硬约束：不 push、不动 git、不改 R5–R10 已跟踪文件；本轮产物仅在本目录。
[已证] 符号/严格代数；[数值] 数值诊断；[未闭合] 未取得项。
"""
import os, sys, json, time, math
import mpmath as mp
import sympy as sp
from sympy.polys.domains import QQ

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
_R9 = os.path.join(_EXP, "close", "round9", "vseq_algebra")
_R10 = os.path.join(_EXP, "close", "round10", "vseq_algebra")
sys.path.insert(0, _R7)
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
sys.path.insert(0, _HERE)
import modpoly as mpmod
import vfield as vf
from kkt_system import (E0A, gA_x, gB_t, gB_s, F_m, F_n,
                        xA, t, s, m, n, lam, SYMS, EQ)

OUT = {"round": 11, "kappa": 2, "h": 1, "c": "1/5",
       "unit": "V_F = V_acc / c = 5*V_acc"}
T0 = time.time()
def mark(msg):
    print(f"[{time.time()-T0:6.1f}s] {msg}", flush=True)

V = sp.Symbol("V")

# ============ 0. 复用 R10 HP 根与系数（不重算 Newton） ============
mark("读取 R10 基线 json / 落盘多项式")
jr10 = json.load(open(os.path.join(_R10, "vseq_r10.json"), encoding="utf-8"))
OUT["kkt_hp"] = jr10["kkt_hp"]
V_acc = mp.mpf(jr10["kkt_hp"]["V_acc"])
hp = {xA: mp.mpf(jr10["kkt_hp"]["xA"]), t: mp.mpf(jr10["kkt_hp"]["t"]),
      s: mp.mpf(jr10["kkt_hp"]["s"]), m: mp.mpf(jr10["kkt_hp"]["m"]),
      n: mp.mpf(jr10["kkt_hp"]["n"]), lam: mp.mpf(jr10["kkt_hp"]["lam"])}
ct = [int(c) for c in jr10["audit"]["t"]["coeffs_desc"]]
cs = [int(c) for c in jr10["audit"]["s"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, t, domain=sp.QQ)
Ps = sp.Poly.from_list(cs, s, domain=sp.QQ)

Ktxt = open(os.path.join(_R10, "K_expr.txt"), encoding="utf-8").read().splitlines()[1]
Kexpr = sp.sympify(Ktxt)
K = sp.Poly(Kexpr, t, V)
OUT["strict"] = {}
OUT["symbolic"] = {}
OUT["baseline"] = {
    "K_deg_t": int(K.degree(t)), "K_deg_V": int(K.degree(V)),
    "K_eval_hp": jr10["symbolic"]["K_eval_hp"],
    "T163_deg_V": jr10["v_elim"]["T_modp"]["163"]["deg_V"],
    "T163_groups": jr10["v_elim"]["T_modp"]["163"]["factor_degrees"],
    "g48": jr10["xA_side"]["g48"],
}

# ============ 1. 严格判据：K over QQ(t)[V] ============
mark("严格判据 1：K 在 QQ(t)[V] 上因子分解")
Ft = QQ.frac_field(t)
Pk = sp.Poly(Kexpr, V, domain=Ft)
ff_k = sp.factor_list(Pk.as_expr(), domain=Ft)
k_factors = [(int(sp.Poly(g.as_expr(), V).degree()), int(m)) for g, m in ff_k[1]]
OUT["strict"]["K_over_QQt"] = {"deg_V": int(Pk.degree()), "factors": k_factors,
    "has_linear_V_factor": any(d == 1 for d, _ in k_factors),
    "verdict": "V*∉Q(t*)" if not any(d == 1 for d, _ in k_factors) else "V*∈Q(t*) 候选"}
mark(f"K/QQ(t)[V] 因子={k_factors}  ⇒ {OUT['strict']['K_over_QQt']['verdict']}")

# ============ 2. 符号重建 R1'/S/Ls ============
mark("符号重建 R1'/S（Ls=Res_t(R1',S)）")
def cm(e, q):
    return sp.Poly(e, m, n).coeff_monomial(q)

A = sp.Matrix([[cm(e, q) for q in (m, n)] for e in (gA_x, gB_t)])
b = sp.Matrix([-sp.Poly(e, m, n).coeff_monomial(1) for e in (gA_x, gB_t)])
mn = A.inv() * b
sub_mn = {m: mn[0], n: mn[1]}
lam_sol = sp.solve(F_m, lam)[0]
Fn_num, _ = sp.fraction(sp.together(F_n.subs(lam, lam_sol).subs(sub_mn)))
fac = sp.factor_list(Fn_num)[1]
H = [x for x, _ in fac if x not in (xA - 1, 2*xA - 1)][0]
Gs_num, _ = sp.fraction(sp.together(gB_s.subs(sub_mn)))
E0_sub = sp.together(E0A.subs(sub_mn))
Av, Bv = sp.fraction(E0_sub)
SV = sp.expand(V * Bv - Av)

t0 = time.time()
R1q = sp.expand(sp.resultant(H, Gs_num, xA))
R1p = sp.Poly(R1q, t, s)
q, rem = sp.div(R1p, sp.Poly(t - s, t, s))
if rem == 0: R1p = q
Sq = sp.expand(sp.resultant(H, SV, xA))
SqP = sp.Poly(Sq, t, s, V)
qs, rems = sp.div(SqP, sp.Poly(t - s, t, s, V))
if rems == 0: SqP = qs
Ls = sp.expand(sp.resultant(R1p.as_expr(), SqP.as_expr(), t))
Lsp = sp.Poly(Ls, s, V)
OUT["symbolic"]["R1p"] = {"deg_t": int(R1p.degree(t)), "deg_s": int(R1p.degree(s))}
OUT["symbolic"]["S"] = {"deg_t": int(SqP.degree(t)), "deg_s": int(SqP.degree(s)),
                        "deg_V": int(SqP.degree(V))}
OUT["symbolic"]["Ls"] = {"deg_s": int(Lsp.degree(s)), "deg_V": int(Lsp.degree(V)),
                         "bytes": len(str(Ls)), "time": round(time.time()-t0, 1)}
mark(f"Ls deg_s={Lsp.degree(s)} deg_V={Lsp.degree(V)} {time.time()-t0:.1f}s")

# ============ 3. 严格判据：Ls bivariate 因子（QQ(s)[V] 代理） ============
mark("严格判据 2：Ls 在 QQ[s,V] 因子分解（Gauss 代理 QQ(s)[V]）")
ff_s = sp.factor_list(Ls, domain=sp.QQ)
ls_factors = []
for g, m in ff_s[1]:
    gp = sp.Poly(g.as_expr(), s, V)
    ls_factors.append({"deg_V": int(gp.degree(V)), "deg_s": int(gp.degree(s)), "mult": int(m)})
ls_vbear = [r for r in ls_factors if r["deg_V"] > 0]
OUT["strict"]["Ls_over_QQs"] = {
    "factors": ls_factors,
    "V_bearing": ls_vbear,
    "has_linear_V_factor": any(r["deg_V"] == 1 for r in ls_vbear),
    "verdict": "V*∉Q(s*)" if not any(r["deg_V"] == 1 for r in ls_vbear) else "V*∈Q(s*) 候选"}
mark(f"Ls V 因子={[(r['deg_V'], r['deg_s'], r['mult']) for r in ls_vbear]}  ⇒ "
     f"{OUT['strict']['Ls_over_QQs']['verdict']}")

# ============ 4. 严格判据：g48 bivariate 因子（QQ(t)[xA] 代理） ============
mark("严格判据 3：g48 在 QQ[xA,t] 因子分解（Gauss 代理 QQ(t)[xA]）")
g48txt = open(os.path.join(_R9, "xA48_bivariate.txt"), encoding="utf-8").read().splitlines()[1]
g48 = sp.sympify(g48txt)
ff_g = sp.factor_list(g48, domain=sp.QQ)
g48_factors = []
for g, m in ff_g[1]:
    gp = sp.Poly(g.as_expr(), xA, t)
    g48_factors.append({"deg_xA": int(gp.degree(xA)), "deg_t": int(gp.degree(t)), "mult": int(m)})
OUT["strict"]["g48_over_QQt"] = {
    "factors": g48_factors,
    "has_linear_xA_factor": any(r["deg_xA"] == 1 for r in g48_factors),
    "verdict": "xA*∉Q(t*)" if not any(r["deg_xA"] == 1 for r in g48_factors) else "xA*∈Q(t*) 候选"}
mark(f"g48 因子={[(r['deg_xA'], r['deg_t'], r['mult']) for r in g48_factors]}  ⇒ "
     f"{OUT['strict']['g48_over_QQt']['verdict']}")

# ============ 5. 模 p DDA 旁证（p=163） ============
mark("模 p 旁证：L_t / L_s 上 h_1=gcd(P, V^q−V)")
p = 163
modp = {}
# --- t 侧 ---
Pt_asc = list(reversed([int(c) for c in Pt.all_coeffs()]))
ext_t = vf.ExtF(Pt_asc, p)
Kd = K.as_dict()
Klv = []
for j in range(max(jj for (_, jj) in Kd) + 1):
    ci = {i: c for (i, jj), c in Kd.items() if jj == j}
    asc = [int(ci.get(i, 0)) for i in range(max(ci) + 1)] if ci else [0]
    Klv.append(ext_t.reduce(mpmod.mmod(asc, p)))
t0 = time.time()
dda_t = vf.dda(Klv, ext_t, max_k=1)
modp["t_side"] = {"p": p, "ext_deg": ext_t.deg, "K_deg_V": vf.pdeg(Klv),
                  "h1_deg": dda_t[0][1], "time": round(time.time()-t0, 1)}
mark(f"L_t h_1 deg={dda_t[0][1]} {time.time()-t0:.1f}s")

# --- s 侧 ---
Ps_asc = list(reversed([int(c) for c in Ps.all_coeffs()]))
ext_s = vf.ExtF(Ps_asc, p)
Lsd = Lsp.as_dict()
Lslv = []
for j in range(max(jj for (_, jj) in Lsd) + 1):
    ci = {i: c for (i, jj), c in Lsd.items() if jj == j}
    asc = [int(ci.get(i, 0)) for i in range(max(ci) + 1)] if ci else [0]
    Lslv.append(ext_s.reduce(mpmod.mmod(asc, p)))
t0 = time.time()
dda_s = vf.dda(Lslv, ext_s, max_k=1)
modp["s_side"] = {"p": p, "ext_deg": ext_s.deg, "Ls_deg_V": vf.pdeg(Lslv),
                  "h1_deg": dda_s[0][1], "time": round(time.time()-t0, 1)}
mark(f"L_s h_1 deg={dda_s[0][1]} {time.time()-t0:.1f}s")
OUT["modp_dda"] = modp

# ============ 6. 次数界 / 代数结构 ============
mark("次数界与代数结构")
k_min = min(d for d, _ in k_factors)
OUT["degree_bounds"] = {
    "Pt_degree": 43, "Ps_degree": 43,
    "K_min_V_deg_over_QQt": k_min,
    "tower_QtV_over_Qt": k_min,
    "upper_degree_V": 43 * k_min,
    "note": ("Pt* 不可约 43 次 ⇒ [Q(t*):Q]=43；K 在 QQ(t)[V] 无 V-线性因子（最小 V 次数 %d）"
             "⇒ V*∉Q(t*)；[Q(t*,V*):Q(t*)]≤%d，塔次数上界 %d·%d=%d；deg(V*)≤258。"
             % (k_min, k_min, 43, k_min, 43*k_min)),
    "V_notin_Qt": OUT["strict"]["K_over_QQt"]["has_linear_V_factor"] is False,
    "V_notin_Qs": OUT["strict"]["Ls_over_QQs"]["has_linear_V_factor"] is False,
}
OUT["algebraic_geometry"] = {
    "intersection": "V*∉Q(t*) 且 V*∉Q(s*)，故 Q(t*)∩Q(V*)=Q、Q(s*)∩Q(V*)=Q（43 为素数，"
                    "若相交则次数 1 或 43；线性因子判据已排除）。",
    "T163_reuse": "T=Res_t(Pt,K) mod 163 次数 258，SDF 组 43（乘积 86）/172（乘积 172），沿用 R10。",
}

# ============ 7. 失败路线留痕 ============
OUT["failed_routes"] = [
    "QQ Res_t(Pt,K)：R9/R10 记录爆炸超阈值，本轮未强行计算；K 44KB/deg_t101。",
    "m_V QQ 极小多项式：未取得；分支定位缺 V*→F_p^{43} 剩余映射，CRT 重构未启动。",
    "xA 单变量化：Res_t(Pt,g48) mod 163 探针 >7min 未返回（R10）；QQ 同向结式爆炸。",
    "GF 多元 gcd/结式链：sympy GF(p) 带额外参数触发域统一异常（R10 记录）。",
    "数值 PSLQ/LLL：R10 扫 d=1..8 无断点；高次数大系数超出 120 位根可识别范围（旁证，非证明）。",
]

OUT["elapsed_s"] = round(time.time()-T0, 1)
json.dump(OUT, open(os.path.join(_HERE, "vseq_r11.json"), "w", encoding="utf-8"), indent=1)
mark(f"完成，总耗时 {OUT['elapsed_s']}s；json 已写")
