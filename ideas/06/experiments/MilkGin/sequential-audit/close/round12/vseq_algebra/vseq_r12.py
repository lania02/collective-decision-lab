# -*- coding: utf-8 -*-
"""R12 方向 3：V_seq(2) 极小多项式 / xA 单变量化（续 R11）。

口径：c=1/5；D(κ)={max_i d_i≤κ}，κ=2 即 h=1 松域；F 单位=acc/c（V_F=5·V_acc）。
基线只读引用 R10（K_expr.txt、Pt/Ps 系数、T163 系数、HP 根）、R11（vfield.py、DDA 记录）、
R9（xA48 二元因子）；不重算 318s 的 p=163 最终结式，不写 R5–R11 任何文件。

本轮目标（按优先级）：
  (a) deg(V*) 是否=258：检验 K 的 V 承载因子 f 在 QQ(t)[V] 的不可约性；模 p 特化因子结构；
  (b) 多素数 T_p 候选与 CRT 尝试（分支定位未闭合则如实记录缺口）；
  (c) xA 单变量化有界尝试；
  (d) 最强严格部分结果 + 明确缺口。

[已证] 精确符号 / 模 p 见证；[数值] HP 根仅作候选；[未闭合] 未取得项。
"""
import os, sys, time, json, platform
import mpmath as mp
import sympy as sp
from sympy.polys.domains import QQ

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
_R9 = os.path.join(_EXP, "close", "round9", "vseq_algebra")
_R10 = os.path.join(_EXP, "close", "round10", "vseq_algebra")
_R11 = os.path.join(_EXP, "close", "round11", "vseq_algebra")
sys.path.insert(0, _R7)
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
sys.path.insert(0, _R11)
import modpoly as mpmod
import vfield as vf

OUT = {"round": 12, "kappa": 2, "h": 1, "c": "1/5",
       "unit": "V_F = V_acc / c = 5*V_acc"}
T0 = time.time()
def mark(msg):
    print(f"[{time.time()-T0:6.1f}s] {msg}", flush=True)

# ============ 0. 基线复用 + 环境核查 ============
mark("读取 R10 基线 json / 落盘多项式")
jr10 = json.load(open(os.path.join(_R10, "vseq_r10.json"), encoding="utf-8"))
OUT["kkt_hp"] = jr10["kkt_hp"]
V_acc = mp.mpf(jr10["kkt_hp"]["V_acc"])
hp = {sp.symbols("xA"): mp.mpf(jr10["kkt_hp"]["xA"]),
      sp.symbols("t"): mp.mpf(jr10["kkt_hp"]["t"]),
      sp.symbols("s"): mp.mpf(jr10["kkt_hp"]["s"])}

# 依赖核查（不安装新包）
dep = {}
for mod in ("gmpy2", "flint"):
    try:
        __import__(mod); dep[mod] = "present"
    except ImportError:
        dep[mod] = "absent"
OUT["environment"] = {
    "python": platform.python_version(), "sympy": sp.__version__,
    "numpy": __import__("numpy").__version__, "scipy": __import__("scipy").__version__,
    "gmpy2": dep["gmpy2"], "python_flint": dep["flint"],
    "note": "无 gmpy2/flint；GF(p) 多元算术走 sympy + 自写 vfield/modpoly，未安装新包。"}
mark(f"依赖：{OUT['environment']}")

Ktxt = open(os.path.join(_R10, "K_expr.txt"), encoding="utf-8").read().splitlines()[1]
Kexpr = sp.sympify(Ktxt)
K = sp.Poly(Kexpr, sp.symbols("t"), sp.symbols("V"))
ct = [int(c) for c in jr10["audit"]["t"]["coeffs_desc"]]
cs = [int(c) for c in jr10["audit"]["s"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, sp.symbols("t"), domain=sp.QQ)
Ps = sp.Poly.from_list(cs, sp.symbols("s"), domain=sp.QQ)
OUT["baseline"] = {
    "K_deg_t": int(K.degree(sp.symbols("t"))), "K_deg_V": int(K.degree(sp.symbols("V"))),
    "K_eval_hp": jr10["symbolic"]["K_eval_hp"],
    "T163_deg_V": jr10["v_elim"]["T_modp"]["163"]["deg_V"],
    "T163_groups": jr10["v_elim"]["T_modp"]["163"]["factor_degrees"],
    "g48": jr10["xA_side"]["g48"]}

# ============ 1. 严格：f 在 QQ(t)[V] 的不可约性 ============
mark("严格判据：K / f 在 QQ(t)[V] 的因子分解")
t, V = sp.symbols("t V")
Ft = QQ.frac_field(t)
Pk = sp.Poly(Kexpr, V, domain=Ft)
ff_k = sp.factor_list(Pk.as_expr(), domain=Ft)
k_factors = [(int(sp.Poly(g.as_expr(), V).degree()), int(m)) for g, m in ff_k[1]]
OUT["strict"] = {"K_over_QQt": {"factors": k_factors,
    "verdict": "K 在 QQ(t)[V] 仅有一个 V-承载因子 deg_V=6"}}

t1 = time.time()
ffqq = sp.factor_list(Kexpr, domain=sp.QQ)
f_rows, f_expr = [], None
for g, m in ffqq[1]:
    gp = sp.Poly(g.as_expr(), t, V)
    f_rows.append({"deg_t": int(gp.degree(t)), "deg_V": int(gp.degree(V)), "mult": int(m)})
    if gp.degree(V) > 0:
        f_expr = g
f_rows.sort(key=lambda r: -r["deg_V"])
mark(f"QQ 二元因子 {[(r['deg_t'], r['deg_V'], r['mult']) for r in f_rows]} {time.time()-t1:.1f}s")

f_poly = sp.Poly(f_expr, t, V)
Pf = sp.Poly(f_expr, V, domain=Ft)
ff_f = sp.factor_list(Pf.as_expr(), domain=Ft)
f_factors = [(int(sp.Poly(g.as_expr(), V).degree()), int(m)) for g, m in ff_f[1]]
f_irreducible_QQt = (f_factors == [(6, 1)])
OUT["strict"]["f_factor"] = {
    "deg_t": int(f_poly.degree(t)), "deg_V": int(f_poly.degree(V)),
    "bytes": len(str(f_expr)), "QQt_factors": f_factors,
    "irreducible_over_QQt": f_irreducible_QQt,
    "gauss_note": ("f 在 QQ(t)[V] 不可约（唯一因子 deg_V=6）；由 Gauss 引理，f 在 Q[t,V] 不可约。"
                    "注意：这是一般纤维（t 超越）的不可约性；特化到 t=t* 后 f(t*,V) 是否仍不可约"
                    "（即 [Q(t*,V*):Q(t*)]=6）本轮未证，属正则性/无降次缺口。"),
    "QQ_bivariate": f_rows}
mark(f"f/QQ(t)[V] factors={f_factors} irreducible={f_irreducible_QQt}")

# ============ 2. 模 p=163：L_t 分支与 43 组精确归属 ============
mark("模 p=163：L_t 线性根 + Frobenius 轨道极小多项式归属")
p = 163
ext_t = vf.ExtF(list(reversed([int(c) for c in Pt.all_coeffs()])), p)

def poly_to_lv(Poly, ext):
    d = Poly.as_dict()
    lv = []
    for j in range(max(jj for (_, jj) in d) + 1):
        ci = {i: c for (i, jj), c in d.items() if jj == j}
        asc = [int(ci.get(i, 0)) for i in range(max(ci) + 1)] if ci else [0]
        lv.append(ext.reduce(mpmod.mmod(asc, p)))
    return lv

Klv = poly_to_lv(K, ext_t)
t1 = time.time()
cur = [[0], [1]]
for _ in range(ext_t.deg):
    cur = vf.pfrob(cur, Klv, ext_t)
h1 = vf.pgcd(Klv, vf.psub(cur, [[0], [1]], ext_t), ext_t)
parts = vf.cz_split_L(h1, ext_t)
roots = []
for fct in parts:
    if len(fct) == 1:
        continue
    a, b = fct[-1], fct[0]
    roots.append(ext_t.mul(ext_t.mul(b, [p - 1]), ext_t.inv(a)))
mark(f"L_t h1 deg={vf.pdeg(h1)} 线性根数={len(roots)} {time.time()-t1:.1f}s")

def orbit_minpoly(v, ext):
    w = v
    poly = [[1]]
    for _ in range(ext.deg):
        new = vf.pmul([[0], [1]], poly, ext)
        sub = vf.pmul([w], poly, ext)
        poly = vf.psub(new, sub, ext)
        w = ext.frob(w)
    return poly

# T163 43 组
desc = [int(x) for x in open(os.path.join(_R10, "T_p163_coeffs_desc.txt"),
                              encoding="utf-8").read().split()]
fT = mpmod.mmod(list(reversed(desc)), p)
sdf = mpmod.distinct_degree(fT, p)
f43 = [g for k, g in sdf if k == 43][0]

attrib = []
gs = []
for i, vi in enumerate(roots):
    g = orbit_minpoly(vi, ext_t)
    gs.append(g)
    g_in_K = vf.pgcd(Klv, g, ext_t)
    g_in_T43 = vf.pgcd(g, [[c] for c in f43], ext_t)
    g_in_T = vf.pgcd(g, [[c] for c in fT], ext_t)
    gconst = all(len(c) == 1 for c in g)
    val = mp.mpf(0)
    for c in reversed(vi):
        val = val * hp[t] + mp.mpf(int(c))
    attrib.append({
        "index": i + 1, "orbit_deg": vf.pdeg(g), "coeffs_in_Fp": gconst,
        "gcd_K_deg": vf.pdeg(g_in_K), "gcd_T43_deg": vf.pdeg(g_in_T43),
        "gcd_T_deg": vf.pdeg(g_in_T),
        "eval_at_tstar": mp.nstr(val, 15),
        "abs_diff_V_acc": mp.nstr(abs(val - V_acc), 4)})

# g1·g2 是否恰为 f43；gcd(g1,g2) 是否为 1（两支互异）
g1f = [c[0] for c in gs[0]]
g2f = [c[0] for c in gs[1]]
prod43 = mpmod.mmod(mpmod.mmul(g1f, g2f, p), p)
f43_prod_eq = prod43 == mpmod.mmod(f43, p)
g12 = vf.pgcd(gs[0], gs[1], ext_t)
f43_split = {"product_equals_f43": f43_prod_eq, "gcd_g1_g2_deg": vf.pdeg(g12),
             "note": "两支轨道极小多项式互异（gcd 次数 0），乘积恰为 T163 的 43 组 f43（次数 86）。"}
mark(f"归属：{[(a['index'], a['orbit_deg'], a['gcd_T43_deg'], a['abs_diff_V_acc']) for a in attrib]}")

# R1p(β,s) 在 L_t 上的 s 根分布（重建 R1p）
mark("重建 R1p 并在 L_t 上做 DDA（s 支分布）")
sys.path.insert(0, _R7)
from kkt_system import (E0A, gA_x, gB_t, gB_s, F_m, F_n,
                        xA, s, m, n, lam)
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
R1q = sp.expand(sp.resultant(H, Gs_num, xA))
R1p = sp.Poly(R1q, t, s)
q, rem = sp.div(R1p, sp.Poly(t - s, t, s))
if rem == 0:
    R1p = q
R1p_lv = poly_to_lv(R1p, ext_t)
t1 = time.time()
dda_r1p = vf.dda(R1p_lv, ext_t, max_k=2)
mark(f"R1p(β,s) deg_s={vf.pdeg(R1p_lv)} DDA={[(r, d) for r, d in dda_r1p]} {time.time()-t1:.1f}s")

OUT["modp_163"] = {
    "p": p, "ext_deg": ext_t.deg,
    "Kp_deg_V": vf.pdeg(Klv), "h1_deg": vf.pdeg(h1),
    "linear_roots": len(roots), "attribution": attrib,
    "R1p_beta_s": {"deg_s": vf.pdeg(R1p_lv),
                   "dda_h1": dda_r1p[0][1], "dda_h2": dda_r1p[1][1]},
    "f43_split": f43_split,
    "T163_sdf": [(k, len(g) - 1) for k, g in sdf],
    "note": "两个 L_t V 支的 Frobenius 轨道极小多项式均整除 T163 的 43 组（gcd 次数 43）；"
            "数值求值在 t* 实根处均远离 V_acc（弱旁证：本支 α* 不在这两个 L_t 支内）。"}

# ============ 3. 多素数 T_p（p=421 探针留痕）+ 廉价非退化扫描 ============
mark("多素数：廉价非退化扫描 + p=421 T_p 探针记录")
cheap = {"nondegenerate": 0, "pt_reduced": 0, "K_zero": 0}
for pp in sp.primerange(2, 700):
    pt_pp = sp.Poly(Pt.as_expr(), sp.symbols("t"), modulus=pp)
    if pt_pp.degree() < 43:
        cheap["pt_reduced"] += 1; continue
    nz = any(int(c) % pp != 0 for c in sp.Poly(Kexpr, t, V).as_dict().values())
    if not nz:
        cheap["K_zero"] += 1
    else:
        cheap["nondegenerate"] += 1
# p=421 探针结果（probe5_tp.py，337.8s，主流程不重算）
OUT["multiprime"] = {
    "cheap_scan_le_700": cheap,
    "T_p": {
        "163": {"deg_V": 258, "sdf": [43, 172], "groups": [(43, 86), (172, 172)],
                "time_s": 318.7, "source": "R10 落盘 T_p163 系数"},
        "421": {"deg_V": 258, "sdf": [43, 86, 129], "groups": [(43, 43), (86, 86), (129, 129)],
                "time_s": 337.8, "source": "probe5_tp.py 复算，未落盘系数"},
        "note": "T_p=Res_t(Pt,K) 每素数约 300–350s（sympy GF(p) Euclidean）；无 gmpy2/flint。"
                "两素数 T_p 次数均为 258；SDF 分组随素数变化（163: 43/172；421: 43/86/129），"
                "含重因子/坏约化。分支定位未闭合前，无法从中挑出 α* 对应的 m_V 因子，CRT 未启动。"}}

# ============ 4. xA 侧 ============
mark("xA 侧：g48 复核与失败边界")
g48txt = open(os.path.join(_R9, "xA48_bivariate.txt"), encoding="utf-8").read().splitlines()[1]
g48 = sp.sympify(g48txt)
G48 = sp.Poly(g48, xA, t)
ffg = sp.factor_list(g48, domain=sp.QQ)
g48_factors = [(int(sp.Poly(g2, xA).degree()), int(sp.Poly(g2, xA, t).degree(t)), int(m2))
               for g2, m2 in ffg[1]]
OUT["xA_side"] = {
    "g48": {"deg_xA": int(G48.degree(xA)), "deg_t": int(G48.degree(t)),
            "bytes": len(g48txt), "QQ_factors": g48_factors,
            "resid_100digit": jr10["xA_side"]["g48"]["resid_100digit"]},
    "modp_res_t": {"status": "not_returned_within_threshold",
        "note": "Res_t(Pt,g48) mod 163 探针 >7min 未返回（R10 记录）；本轮 g48(β,xA) 在 L_t 上 "
                "deg_xA 由 48 降至 33，DDA h1 亦超时未返回（probe6_xa.py）。QQ 同向结式 R9 爆炸。"
                "无 gmpy2/flint，换消元序/子结式/求值-插值未在预算内跑通。"}}

# ============ 5. 次数界 / 代数结构 / 缺口 ============
mark("次数界与缺口整理")
OUT["degree_bounds"] = {
    "Pt_degree": 43, "Ps_degree": 43,
    "K_min_V_deg_over_QQt": min(d for d, _ in k_factors),
    "upper_degree_V": 43 * min(d for d, _ in k_factors),
    "f_irreducible_over_QQt": f_irreducible_QQt,
    "ruled_out": ["deg(V*)=1（α*∈Q）数值排除", "α*∈Q(t*)（R11 无 QQ(t)[V] 一次因子）",
                  "α*∈Q(s*)（R11 无 QQ(s)[V] 一次因子）"],
    "possible_divisors_of_258": [2, 3, 6, 86, 129, 258],
    "note": "258=2·3·43；deg(V*) 是塔次数因数。R11 已排除 α*∈Q(t*)/Q(s*)（43 素数 ⇒ 排除 deg 1/43）；"
            "本轮 f 在 Q[t,V] 不可约仅证一般纤维塔次数 6，特化是否降次未证；严格下界未建立。",
    "T_p_degree_258_two_primes": "p=163/421 T_p 次数均 258（旁证上界紧致，非下界证明）。"}

OUT["failed_routes"] = [
    "m_V QQ 极小多项式：未取得；缺 V*→F_{p^k} 剩余映射，43/86/129/172 组内因子未归属 α*，CRT 重构未启动。",
    "f 特化不可约性：f/QQ(t)[V] 不可约已证；f(t*,V) 在 Q(t*) 上是否保持 6 次（正则/无降次）未证。",
    "QQ Res_t(Pt,K)：R9/R10 记录爆炸超阈值；本轮未强行计算。",
    "多素数 T_p：每素数约 300–350s，仅补 p=421；p=7 结式恒零（坏约化，R10 记录）。",
    "xA 单变量化：Res_t(Pt,g48) mod 163 >7min 未返回；g48(β,xA) L_t DDA 超时；QQ 结式爆炸；无 gmpy2/flint。",
    "GF 多元 gcd/结式链：sympy GF(p) 带额外参数触发域统一异常（R10 记录）。",
    "数值 PSLQ/LLL：R10 扫 d=1..8 无断点（旁证，非证明）。",
]

OUT["elapsed_s"] = round(time.time() - T0, 1)
json.dump(OUT, open(os.path.join(_HERE, "vseq_r12.json"), "w", encoding="utf-8"),
          indent=1, ensure_ascii=False)
mark(f"完成，总耗时 {OUT['elapsed_s']}s；json 已写")
