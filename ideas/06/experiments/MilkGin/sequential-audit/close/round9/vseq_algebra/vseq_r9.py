# -*- coding: utf-8 -*-
"""R9 方向 3：V_seq(2) 的极小多项式 / 代数刻画。

口径：c=1/5；D(κ)={max_i d_i≤κ}，κ=2 即 h=1 松域；F 单位=acc/c（V_F=5·V_acc）。
复用 R7 kkt_system 符号 KKT 系统与 R8 已得的 43 次 t/s 候选（只读引用 R8 json）。

流程（可复算，exit 0）：
  1. mpmath 120 位 Newton 细化 KKT 根；
  2. 重建 r-only 三式 H/Gs/FV 与 V=Av/Bv 有理式；
  3. Pt*/Ps* 候选核验：QQ 分解、平方无因子、残差、Sturm 实根计数与隔离区间、
     扩素数扫描（≤2000）找模 p 不可约见证；
  4. xA 侧 19 次因子的替代结式配对重试；
  5. V 消元各路线（有界时间）+ 模素数结式链次数下界；
  6. LLL/PSLQ 数值识别扫描（旁证）；
  7. Groebner 基维数 / 解支 / 对称性描述；结果落 vseq_r9.json。

硬约束：不 push、不动 git、不改 R5–R8 已跟踪文件；本轮产物仅在本目录。
[已证] 符号构造/严格代数；[数值] 数值诊断；[未闭合] 未取得项。
"""
import os, sys, json, time, math
import mpmath as mp
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
_R8 = os.path.join(_EXP, "close", "round8", "vseq_algebra")
sys.path.insert(0, _R7)
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
import modpoly as mpmod
from kkt_system import (E0A, E3B, gA_x, gB_t, gB_s, F_m, F_n, F_V,
                        xA, t, s, m, n, lam, SYMS, EQ)

OUT = {"round": 9, "kappa": 2, "h": 1, "c": "1/5", "unit": "V_F = V_acc / c = 5*V_acc"}
T0 = time.time()
def mark(msg):
    print(f"[{time.time()-T0:6.1f}s] {msg}", flush=True)

# ============ 1. 高精度 KKT 根 ============
mark("HP Newton 细化 KKT 根")
mp.mp.dps = 120
FUN = [sp.lambdify(SYMS, e, "mpmath") for e in EQ]
JF = [[sp.lambdify(SYMS, sp.diff(e, v), "mpmath") for v in SYMS] for e in EQ]

def kkt_resid(y):
    return [mp.mpf(f(*y)) for f in FUN]

guess = [0.0641943875, 0.2928314658, 0.8693176802,
         0.0366787371, 0.5981640076, 0.1133702531]
y = [mp.mpf(str(x)) for x in guess]
for _ in range(20):
    fy = kkt_resid(y)
    if mp.norm(fy, 2) < mp.mpf("1e-100"):
        break
    A = mp.matrix([[mp.mpf(g(*y)) for g in row] for row in JF])
    dy = mp.lu_solve(A, mp.matrix([-v for v in fy]))
    y = [y[i] + dy[i] for i in range(6)]
hp = dict(zip(SYMS, y))
resid_hp = float(mp.norm(kkt_resid(y), 2))
V_acc = mp.mpf(sp.N(E0A.subs(hp), 100))
V_F = V_acc * 5
OUT["kkt_hp"] = {v.name: mp.nstr(val, 30) for v, val in hp.items()}
OUT["kkt_hp"]["V_acc"] = mp.nstr(V_acc, 30)
OUT["kkt_hp"]["V_F"] = mp.nstr(V_F, 30)
OUT["kkt_hp"]["residual_max"] = resid_hp
mark(f"HP residual={resid_hp:.3e}  V_acc={mp.nstr(V_acc,20)}  V_F={mp.nstr(V_F,20)}")

# ============ 2. 符号重建 r-only 系统 ============
mark("符号重建：消 m,n,λ 与 V 有理式")
def cm(e, p):
    return sp.Poly(e, m, n).coeff_monomial(p)
A = sp.Matrix([[cm(e, p) for p in (m, n)] for e in (gA_x, gB_t)])
b = sp.Matrix([-sp.Poly(e, m, n).coeff_monomial(1) for e in (gA_x, gB_t)])
mn = A.inv() * b
sub_mn = {m: mn[0], n: mn[1]}
lam_sol = sp.solve(F_m, lam)[0]
Fn_num, _ = sp.fraction(sp.together(F_n.subs(lam, lam_sol).subs(sub_mn)))
fac = sp.factor_list(Fn_num)[1]
H = [f for f, _ in fac if f not in (xA - 1, 2*xA - 1)][0]
Gs_num, _ = sp.fraction(sp.together(gB_s.subs(sub_mn)))
FV_num, _ = sp.fraction(sp.together(F_V.subs(sub_mn)))
E0_sub = sp.together(E0A.subs(sub_mn))
Av, Bv = sp.fraction(E0_sub)
E3_sub = sp.together(E3B.subs(sub_mn))
A3, B3 = sp.fraction(E3_sub)

def deg_bytes(P, vars_):
    pp = sp.Poly(sp.expand(P), *vars_)
    return {q.name: pp.degree(q) for q in vars_}, len(str(P))

OUT["symbolic"] = {}
for nm, P in (("H", H), ("Gs", Gs_num), ("FV", FV_num)):
    d, by = deg_bytes(P, (xA, t, s))
    OUT["symbolic"][nm] = {"deg": d, "bytes": by}
dA, bA = deg_bytes(Av, (xA, t, s)); dB, bB = deg_bytes(Bv, (xA, t, s))
OUT["symbolic"]["V_fraction_E0A"] = {"deg_A": dA, "bytes_A": bA,
                                    "deg_B": dB, "bytes_B": bB}
OUT["symbolic"]["V_fraction_E3B"] = {"bytes_A3": len(str(A3)), "bytes_B3": len(str(B3))}
mark("H/Gs/FV 与 V=Av/Bv 重建完成")

# R8 的 R1'/R2'（复用 R8 链）
def strip_factor(PolyExpr, factor, vars_=(t, s)):
    P = sp.Poly(PolyExpr, *vars_); f = sp.Poly(factor, *vars_)
    q, rem = sp.div(P, f)
    if rem != 0:
        return None
    return q.as_expr()

t1 = time.time()
R1 = sp.expand(sp.resultant(H, Gs_num, xA))
R2 = sp.expand(sp.resultant(H, FV_num, xA))
R1p = strip_factor(R1, t - s)
R2p = strip_factor(R2, t - s)
OUT["symbolic"]["R1p"] = {"deg": {q.name: sp.Poly(R1p, t, s).degree(q) for q in (t, s)},
                          "bytes": len(str(R1p))}
OUT["symbolic"]["R2p"] = {"deg": {q.name: sp.Poly(R2p, t, s).degree(q) for q in (t, s)},
                          "bytes": len(str(R2p))}
mark(f"R1'/R2' 重建 {time.time()-t1:.1f}s")

# ============ 3. Pt*/Ps* 候选核验 ============
mark("核验 Pt*/Ps* 43 次候选")
jr8 = json.load(open(os.path.join(_R8, "vseq_r8.json")))
ct = [int(c) for c in jr8["irreducible_check"]["t"]["coeffs_desc"]]
cs = [int(c) for c in jr8["irreducible_check"]["s"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, t, domain=sp.QQ)
Ps = sp.Poly.from_list(cs, s, domain=sp.QQ)

def poly_audit(P, var, star, label):
    res = {}
    ff = sp.factor_list(P.as_expr(), domain=sp.QQ)
    res["QQ_factors"] = [(int(sp.Poly(gv, var).degree()), int(m)) for gv, m in ff[1]]
    res["content_gcd"] = math.gcd(*[abs(c) for c in P.all_coeffs()]) if P.all_coeffs() else 0
    # 平方无因子
    Pd = sp.diff(P.as_expr(), var)
    gsq = sp.gcd(P.as_expr(), sp.Poly(Pd, var).as_expr())
    res["squarefree_gcd_deg"] = int(sp.Poly(gsq, var).degree())
    res["squarefree"] = (res["squarefree_gcd_deg"] == 0)
    res["resid_hp"] = float(abs(sp.N(P.as_expr().subs(var, star), 100)))
    # Sturm 实根计数
    res["real_roots_01"] = int(P.count_roots(0, 1))
    roots = []
    for i in range(2000):
        x0 = mp.mpf(i / 2000); x1 = mp.mpf((i + 1) / 2000)
        f = sp.lambdify(var, P.as_expr(), "mpmath")
        try:
            if f(x0) * f(x1) < 0:
                roots.append(mp.findroot(f, (x0, x1)))
        except Exception:
            pass
    res["near_star_count"] = int(sum(1 for r in roots if abs(r - star) < mp.mpf("1e-4")))
    # Sturm 隔离区间：mpmath 定根后取 1e-12 有理紧区间，单次 Sturm 计数核验
    f = sp.lambdify(var, P.as_expr(), "mpmath")
    try:
        rstar = mp.findroot(f, (star - mp.mpf("0.01"), star + mp.mpf("0.01")))
        scale = 10**12
        a = sp.Rational(int(mp.floor(rstar * scale)), scale)
        b = a + sp.Rational(1, scale)
        res["isolate_interval"] = [str(a), str(b)]
        res["isolate_width"] = float(b - a)
        res["isolate_sturm_count"] = int(P.count_roots(a, b))
        res["isolate_root_mpmath"] = mp.nstr(rstar, 25)
    except Exception as e:
        res["isolate_error"] = f"{type(e).__name__}: {e}"
    res["coeffs_desc"] = [str(c) for c in P.all_coeffs()]
    return res

OUT["audit"] = {}
OUT["audit"]["t"] = poly_audit(Pt, t, hp[t], "t")
OUT["audit"]["s"] = poly_audit(Ps, s, hp[s], "s")
mark(f"Pt 残差={OUT['audit']['t']['resid_hp']:.3e}  Ps 残差={OUT['audit']['s']['resid_hp']:.3e}")

# 系数文本落盘
with open(os.path.join(_HERE, "Pt_43_coeffs.txt"), "w") as f:
    f.write("# Pt* high->low coefficients (43 deg, QQ)\n" + "\n".join(map(str, ct)) + "\n")
with open(os.path.join(_HERE, "Ps_43_coeffs.txt"), "w") as f:
    f.write("# Ps* high->low coefficients (43 deg, QQ)\n" + "\n".join(map(str, cs)) + "\n")

# 扩素数扫描：distinct-degree 分区；找 [43] 不可约见证
mark("扩素数扫描 mod-p 不可约见证（≤2000）")
primes = list(sp.primerange(2, 2000))
def modp_scan(P, var, primes):
    coeffs = [int(c) for c in P.all_coeffs()]
    asc = list(reversed(coeffs))
    rows = {}
    witnesses = []
    for p in primes:
        f = mpmod.mmod(asc, p)
        if len(f) - 1 < P.degree():
            rows[str(p)] = "leading_reduced"
            continue
        sdf = mpmod.distinct_degree(f, p)
        parts = [k for k, _ in sdf]
        rows[str(p)] = parts
        if parts == [P.degree()]:
            witnesses.append(p)
    return rows, witnesses

scan_t, wit_t = modp_scan(Pt, t, primes)
scan_s, wit_s = modp_scan(Ps, s, primes)
OUT["modp_scan"] = {"prime_count": len(primes), "t": wit_t, "s": wit_s,
                    "t_partitions": scan_t, "s_partitions": scan_s}
mark(f"mod-p 见证：t={wit_t}  s={wit_s}")

# ============ 4. xA 侧替代结式重试 ============
mark("xA 侧 19 次因子替代配对结式")
Rt = sp.expand(sp.resultant(Gs_num, FV_num, t))
Rf = sp.factor_list(Rt)
xA_star, s_star = hp[xA], hp[s]
f19 = None
xA_rows = []
for gv, mult in Rf[1]:
    gp = sp.Poly(gv.as_expr(), xA, s)
    val = abs(sp.N(gv.as_expr().subs({xA: xA_star, s: s_star}), 30))
    xA_rows.append({"deg_xA": int(gp.degree(xA)), "deg_s": int(gp.degree(s)),
                    "mult": int(mult), "resid": float(val)})
    if gp.degree(xA) == 19 and f19 is None:
        f19 = gv.as_expr()
OUT["xA_side"] = {"factors": xA_rows}

xA_alt = {}
if f19 is not None:
    # Gs_s/FV_s 配对在探针中结式爆炸挂起（>2min），本轮跳过并记录
    pairings = {"H_s": (H, s), "H_t": (H, t)}
    for nm, (Q, elim) in pairings.items():
        t0 = time.time()
        try:
            R = sp.expand(sp.resultant(Q, f19, elim))
            Rf2 = sp.factor_list(R)
            rows = []
            for gv, m2 in Rf2[1]:
                gp = sp.Poly(gv.as_expr(), xA)
                if gp.degree() == 0:
                    continue
                val = abs(sp.N(gv.as_expr().subs({xA: xA_star, t: hp[t], s: s_star}), 30))
                rows.append({"deg_xA": int(gp.degree()), "mult": int(m2),
                             "resid": float(val)})
            rows.sort(key=lambda r: r["resid"])
            xA_alt[nm] = {"time": round(time.time() - t0, 1),
                          "factors": rows[:6]}
            near = [r for r in rows if r["resid"] < 1e-3]
            if near:
                OUT.setdefault("xA_candidates", {})[nm] = near
        except Exception as e:
            xA_alt[nm] = {"error": f"{type(e).__name__}: {e}"}
OUT["xA_side"]["alt_pairings"] = xA_alt
OUT["xA_side"]["skipped_pairings"] = (
    "Res_s(Gs,F19)、Res_s(FV,F19) 在探针中结式爆炸挂起（>2min），本轮未计算；"
    "F19 本身来自 Res_t(Gs,FV)，再与 Gs/FV 配对耦合过强")
mark("xA 替代配对完成")

# ============ 5. V 消元路线（有界） ============
mark("V 消元路线探测（有界时间）")
V = sp.Symbol("V")
SV = sp.expand(V * Bv - Av)
OUT["v_elim"] = {}

# 路线 A：S=Res_xA(H,SV)；K=Res_s(R1',S)；T=Res_t(Pt*,K)
routeA = {}
t0 = time.time()
try:
    S = sp.expand(sp.resultant(H, SV, xA))
    Sp = sp.Poly(S, t, s, V)
    routeA["S"] = {"deg": {q.name: Sp.degree(q) for q in (t, s, V)},
                   "bytes": len(str(S)), "time": round(time.time() - t0, 1)}
    Ss = strip_factor(S, t - s)
    if Ss is not None:
        S = Ss
    t0 = time.time()
    K = sp.expand(sp.resultant(R1p, S, s))
    Kp = sp.Poly(K, t, V)
    routeA["K"] = {"deg_t": int(Kp.degree(t)), "deg_V": int(Kp.degree(V)),
                   "bytes": len(str(K)), "time": round(time.time() - t0, 1)}
    Kv = sp.N(Kp.as_expr().subs({t: hp[t], V: V_acc}), 100)
    routeA["K_eval_hp"] = float(abs(Kv))
    # T 步：K 规模过大则跳过（符号结式不可中断），标记未闭合
    if routeA["K"]["bytes"] > 20000 or routeA["K"]["deg_t"] > 60:
        routeA["T"] = {"skipped": "K 规模超阈值，Res_t 结式爆炸，未在预算内计算"}
    else:
        t0 = time.time()
        try:
            T = sp.expand(sp.resultant(Pt.as_expr(), K, t))
            Tp = sp.Poly(sp.expand(T), V)
            routeA["T"] = {"deg_V": int(Tp.degree(V)), "bytes": len(str(Tp.as_expr())),
                           "time": round(time.time() - t0, 1)}
        except Exception as e:
            routeA["T"] = {"error": f"{type(e).__name__}: {e}",
                           "time": round(time.time() - t0, 1)}
except Exception as e:
    routeA["S"] = {"error": f"{type(e).__name__}: {e}"}
OUT["v_elim"]["routeA_H_paired"] = routeA
mark(f"路线A: {json.dumps({k: v for k, v in routeA.items()}, default=str)[:300]}")

# 路线 B：RV1=Res_xA(Gs,SV), RV2=Res_xA(FV,SV)，记规模/耗时/gcd
routeB = {}
t0 = time.time()
try:
    RV1 = sp.expand(sp.resultant(Gs_num, SV, xA))
    routeB["RV1_bytes"] = len(str(RV1))
    RV2 = sp.expand(sp.resultant(FV_num, SV, xA))
    routeB["RV2_bytes"] = len(str(RV2))
    routeB["time"] = round(time.time() - t0, 1)
    # gcd 在 53KB QQ 多项式上挂起（探针观测），本轮不计算
    routeB["gcd_note"] = "QQ gcd 在大规模多项式上挂起，未计算"
except Exception as e:
    routeB["error"] = f"{type(e).__name__}: {e}"
OUT["v_elim"]["routeB_GsFV_paired"] = routeB
mark(f"路线B: {json.dumps(routeB, default=str)[:300]}")

# 路线 C：模素数结式链（次数下界探测）
routeC = {}
for p in (7, 19, 23):
    try:
        dom = sp.GF(p)
        Hp = sp.Poly(H, xA, t, s, domain=dom)
        Gp = sp.Poly(Gs_num, xA, t, s, domain=dom)
        Fp = sp.Poly(FV_num, xA, t, s, domain=dom)
        Sv = sp.Poly(SV, xA, t, s, V, domain=dom)
        r1 = sp.expand(sp.resultant(Hp, Gp, xA))
        r2 = sp.expand(sp.resultant(Hp, Fp, xA))
        pt_mod = sp.expand(sp.resultant(r1, r2, s))
        ps_mod = sp.expand(sp.resultant(r1, r2, t))
        s_mod = sp.expand(sp.resultant(Hp, Sv, xA))
        k_mod = sp.expand(sp.resultant(r1, s_mod, s))
        kp = sp.Poly(k_mod, t, V, domain=dom)
        tp = sp.Poly(pt_mod, t, domain=dom)
        t_mod = sp.expand(sp.resultant(tp, k_mod, t))
        tpv = sp.Poly(t_mod, V, domain=dom)
        def sdeg(P, q):
            d = P.degree(q)
            return None if d == sp.S.Infinity or d < 0 else int(d)
        routeC[str(p)] = {"Pt_deg_t": sdeg(sp.Poly(pt_mod, t), t),
                          "Ps_deg_s": sdeg(sp.Poly(ps_mod, s), s),
                          "K_deg_t": sdeg(kp, t), "K_deg_V": sdeg(kp, V),
                          "Tmod_deg_V": sdeg(tpv, V)}
    except Exception as e:
        routeC[str(p)] = {"error": f"{type(e).__name__}: {e}"}
OUT["v_elim"]["routeC_modp_resultant"] = routeC
mark(f"路线C 模p链: {json.dumps(routeC, default=str)[:300]}")

# ============ 6. LLL / PSLQ 数值识别（旁证） ============
mark("LLL 数值识别扫描（旁证）")
def lll_scan(x, dmax=8):
    scale = mp.mpf(10**40)
    out = []
    for d in range(1, dmax+1):
        rows = []
        for i in range(d+1):
            row = [0]*(d+1) + [int(mp.mpf(x**i)*scale)]
            row[i] = 1; rows.append(row)
        try:
            red = sp.Matrix(rows).lll().tolist()
            best = min(red, key=lambda r: sum(z*z for z in r[:d+1]))
            c = [int(z) for z in best[:d+1]]
            res = sum(mp.mpf(ci)*(x**i) for i, ci in enumerate(c))
            bit = max((abs(z).bit_length() for z in c), default=0)
            out.append({"d": d, "resid": mp.nstr(abs(res), 4), "maxbit": bit})
        except Exception as e:
            out.append({"d": d, "error": f"{type(e).__name__}: {e}"})
    return out

OUT["lll_scan"] = {
    "V_acc": lll_scan(V_acc),
    "xA": lll_scan(hp[xA]),
    "t": lll_scan(hp[t]),
    "s": lll_scan(hp[s]),
}
mark("LLL 扫描完成")

# ============ 7. Groebner / 代数几何描述 ============
mark("代数几何描述（QQ Groebner 超时，记录失败边界）")
gb_info = {"note": "QQ Groebner lex 基在独立探针中 >3min 未返回（挂起），未在预算内计算；"
                   "维数判断依据结式链：R1',R2' 消 xA 后二元系统，Res_s/Res_t 得单变量 "
                   "Pt/Ps 结式（投影次数 116，因子次数见 audit/candidates），支持零维理想。"}
# Pt 结式总次数与因子次数（R8 candidates）
gb_info["Pt_factor_degrees"] = [(r["deg"], r["mult"]) for r in jr8["candidates"]["t"]]
gb_info["Ps_factor_degrees"] = [(r["deg"], r["mult"]) for r in jr8["candidates"]["s"]]
OUT["algebraic_geometry"] = {"groebner": gb_info}
# 对称性 / 解支（数值诊断沿用 R8 多起点）
OUT["algebraic_geometry"]["symmetry"] = (
    "S3 置换对称：A 世界 (xA,xA,xA) 为对角 stratum；B 世界 (t,t,s) 的 p2/p3 为 S3 置换。"
    "R8 27 起点聚类得 1 个对称代表驻点；其 S3 轨道为同构解支。")
OUT["algebraic_geometry"]["multistart_r8"] = jr8["multistart"]
mark("代数几何描述记录完成")

OUT["elapsed_s"] = round(time.time()-T0, 1)
json.dump(OUT, open(os.path.join(_HERE, "vseq_r9.json"), "w"), indent=1)
mark(f"完成，总耗时 {OUT['elapsed_s']}s；json 已写")
