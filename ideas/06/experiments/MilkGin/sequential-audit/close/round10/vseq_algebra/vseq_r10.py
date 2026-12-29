# -*- coding: utf-8 -*-
"""R10 方向 3：V_seq(2) 极小多项式 / xA 单变量化（续 R9）。

口径：c=1/5；D(κ)={max_i d_i≤κ}，κ=2 即 h=1 松域；F 单位=acc/c（V_F=5·V_acc）。
复用 R7 kkt_system 符号 KKT 系统；Pt*/Ps* 系数只读引用 R8 json；R9 的 xA48 二元因子只读引用。

流程（可复算，exit 0）：
  1. mpmath 120 位 Newton 细化 KKT 根；
  2. 符号重建 r-only 三式 H/Gs/FV 与 V=Av/Bv，R1p、S、K（落盘 K_expr.txt）；
  3. Pt*/Ps* 43 次候选复核：QQ 分解/本原/平方无因子/残差/Sturm 隔离/模 p 见证；
  4. V 消元：K 的 QQ 二元因子分解；模 p 最终步 T_p=Res_t(Pt,K) 次数与因子次数；
     QQ T=Res_t(Pt,K) 按 R9 记录的爆炸边界跳过（不强行计算）；
  5. xA 侧：48 二元因子复核 + 降模消 t 尝试（有界，失败如实记录）；
  6. LLL/PSLQ 低次整数关系扫描（旁证）；
  7. 次数界与代数几何描述；结果落 vseq_r10.json。

硬约束：不 push、不动 git、不改 R5–R9 已跟踪文件；本轮产物仅在本目录。
[已证] 符号构造/严格代数；[数值] 数值诊断；[未闭合] 未取得项。
"""
import os, sys, json, time, math
import mpmath as mp
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
_R8 = os.path.join(_EXP, "close", "round8", "vseq_algebra")
_R9 = os.path.join(_EXP, "close", "round9", "vseq_algebra")
sys.path.insert(0, _R7)
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
import modpoly as mpmod
from kkt_system import (E0A, E3B, gA_x, gB_t, gB_s, F_m, F_n, F_V,
                        xA, t, s, m, n, lam, SYMS, EQ)

OUT = {"round": 10, "kappa": 2, "h": 1, "c": "1/5",
       "unit": "V_F = V_acc / c = 5*V_acc"}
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

# ============ 2. 符号重建 ============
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
V = sp.Symbol("V")
SV = sp.expand(V * Bv - Av)

def deg_bytes(P, vars_):
    pp = sp.Poly(sp.expand(P), *vars_)
    return {q.name: pp.degree(q) for q in vars_}, len(str(pp.as_expr()))

OUT["symbolic"] = {}
for nm, P in (("H", H), ("Gs", Gs_num), ("FV", FV_num)):
    d, by = deg_bytes(P, (xA, t, s))
    OUT["symbolic"][nm] = {"deg": d, "bytes": by}
dA, bA = deg_bytes(Av, (xA, t, s)); dB, bB = deg_bytes(Bv, (xA, t, s))
OUT["symbolic"]["V_fraction"] = {"deg_A": dA, "bytes_A": bA, "deg_B": dB, "bytes_B": bB}

def strip_if(Pexpr, factor, vars_):
    P = sp.Poly(Pexpr, *vars_); f = sp.Poly(factor, *vars_)
    q, rem = sp.div(P, f)
    return q.as_expr() if rem == 0 else Pexpr

t1 = time.time()
R1q = sp.expand(sp.resultant(H, Gs_num, xA))
R1p = strip_if(R1q, t - s, (t, s))
Sq = sp.expand(sp.resultant(H, SV, xA))
SqP = strip_if(Sq, t - s, (t, s, V))
OUT["symbolic"]["R1p"] = {"deg": {q.name: sp.Poly(R1p, t, s).degree(q) for q in (t, s)},
                          "bytes": len(str(R1p))}
OUT["symbolic"]["S"] = {"deg": {q.name: sp.Poly(SqP, t, s, V).degree(q) for q in (t, s, V)},
                        "bytes": len(str(SqP))}
mark(f"R1'/S 重建 {time.time()-t1:.1f}s")

t1 = time.time()
Kq = sp.expand(sp.resultant(R1p, sp.Poly(SqP, t, s, V), s))
Kp = sp.Poly(Kq, t, V)
OUT["symbolic"]["K"] = {"deg_t": int(Kp.degree(t)), "deg_V": int(Kp.degree(V)),
                        "bytes": len(str(Kq)), "time": round(time.time()-t1, 1)}
Kval = abs(sp.N(Kp.as_expr().subs({t: hp[t], V: V_acc}), 100))
OUT["symbolic"]["K_eval_hp"] = float(Kval)
mark(f"K deg_t={Kp.degree(t)} deg_V={Kp.degree(V)} bytes={len(str(Kq))} K(HP)={mp.nstr(Kval,4)}")
with open(os.path.join(_HERE, "K_expr.txt"), "w", encoding="utf-8") as f:
    f.write("# K(t,V)=Res_s(R1',S)，R1'=Res_xA(H,Gs) 剥(t-s)，S=Res_xA(H,SV) 剥(t-s)\n")
    f.write(str(Kq) + "\n")

# ============ 3. Pt*/Ps* 候选复核 ============
mark("复核 Pt*/Ps* 43 次候选")
jr8 = json.load(open(os.path.join(_R8, "vseq_r8.json"), encoding="utf-8"))
ct = [int(c) for c in jr8["irreducible_check"]["t"]["coeffs_desc"]]
cs = [int(c) for c in jr8["irreducible_check"]["s"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, t, domain=sp.QQ)
Ps = sp.Poly.from_list(cs, s, domain=sp.QQ)

def poly_audit(P, var, star, label):
    res = {}
    ff = sp.factor_list(P.as_expr(), domain=sp.QQ)
    res["QQ_factors"] = [(int(sp.Poly(gv, var).degree()), int(m)) for gv, m in ff[1]]
    res["content_gcd"] = math.gcd(*[abs(int(c)) for c in P.all_coeffs()]) if P.all_coeffs() else 0
    Pd = sp.diff(P.as_expr(), var)
    gsq = sp.gcd(P.as_expr(), sp.Poly(Pd, var).as_expr())
    res["squarefree_gcd_deg"] = int(sp.Poly(gsq, var).degree())
    res["squarefree"] = (res["squarefree_gcd_deg"] == 0)
    res["resid_hp"] = float(abs(sp.N(P.as_expr().subs(var, star), 100)))
    res["real_roots_01"] = int(P.count_roots(0, 1))
    f = sp.lambdify(var, P.as_expr(), "mpmath")
    roots = []
    for i in range(2000):
        x0 = mp.mpf(i / 2000); x1 = mp.mpf((i + 1) / 2000)
        try:
            if f(x0) * f(x1) < 0:
                roots.append(mp.findroot(f, (x0, x1)))
        except Exception:
            pass
    res["near_star_count"] = int(sum(1 for r in roots if abs(r - star) < mp.mpf("1e-4")))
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

with open(os.path.join(_HERE, "Pt_43_coeffs.txt"), "w", encoding="utf-8") as f:
    f.write("# Pt* high->low coefficients (43 deg, QQ)\n" + "\n".join(map(str, ct)) + "\n")
with open(os.path.join(_HERE, "Ps_43_coeffs.txt"), "w", encoding="utf-8") as f:
    f.write("# Ps* high->low coefficients (43 deg, QQ)\n" + "\n".join(map(str, cs)) + "\n")

# 模 p distinct-degree 见证（≤2000）
mark("扩素数扫描 mod-p 不可约见证（≤2000）")
primes = list(sp.primerange(2, 2000))
def modp_scan(P, var, primes):
    asc = list(reversed([int(c) for c in P.all_coeffs()]))
    rows, witnesses = {}, []
    for p in primes:
        f = mpmod.mmod(asc, p)
        if len(f) - 1 < P.degree():
            rows[str(p)] = "leading_reduced"; continue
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

# ============ 4. V 消元 ============
mark("V 消元：K QQ 二元因子分解 + 模 p 最终步")
v_elim = {}

# 4a. K 的 QQ 因子分解（bivariate Q[t,V]）
t1 = time.time()
try:
    kff = sp.factor_list(Kq, domain=sp.QQ)
    krows = []
    for gv, m in kff[1]:
        gp = sp.Poly(gv.as_expr(), t, V)
        val = abs(sp.N(gv.as_expr().subs({t: hp[t], V: V_acc}), 60))
        krows.append({"deg_t": int(gp.degree(t)), "deg_V": int(gp.degree(V)),
                      "mult": int(m), "resid_hp": float(val), "bytes": len(str(gv))})
    krows.sort(key=lambda r: r["resid_hp"])
    v_elim["K_QQ_factors"] = krows
    mark(f"K QQ 因子 {[(r['deg_t'], r['deg_V'], r['mult']) for r in krows]} {time.time()-t1:.1f}s")
except Exception as e:
    v_elim["K_QQ_factors_error"] = f"{type(e).__name__}: {e}"
    mark(f"K QQ 因子分解失败 {type(e).__name__}: {e}")

# 4b. 模 p 最终步 T_p=Res_t(Pt,K)；记录次数与因子次数（不再做多元 GF 链）
# p=7 在探针中结式恒零（退化），主流程只跑非退化素数 163；7 的结果见 v_elim 备注。
modp_primes = [163]
Tmod = {}
for p in modp_primes:
    t1 = time.time()
    try:
        dom = sp.GF(p)
        Kpp = sp.Poly(Kq, t, V, domain=dom)
        Pt_p = sp.Poly(Pt.as_expr(), t, V, domain=dom)
        T = sp.resultant(Pt_p, Kpp, t)
        Tp = sp.Poly(T, V, domain=dom)
        if Tp.is_zero or Tp.degree(V) < 0:
            Tmod[str(p)] = {"degenerate": True, "time": round(time.time()-t1, 1)}
            mark(f"p={p} T_p 退化（结式恒零） {time.time()-t1:.1f}s")
            continue
        asc = list(reversed([int(c) % p for c in Tp.all_coeffs()]))
        fmod = mpmod.mmod(asc, p)
        sdf = mpmod.distinct_degree(fmod, p)
        groups = [{"k": k, "product_deg": len(g)-1} for k, g in sdf]
        fac_deg = [g["k"] for g in groups]
        Tmod[str(p)] = {"deg_V": int(Tp.degree(V)), "factor_degrees": fac_deg, "groups": groups,
                        "note": "43 组为 m_V mod p 候选；T mod p 含重因子（结式多重性），平方无因子结构未完全分解。",
                        "bytes": len(str(Tp.as_expr())), "time": round(time.time()-t1, 1)}
        # 落盘 T_p 系数（续跑用）
        with open(os.path.join(_HERE, f"T_p{p}_coeffs_desc.txt"), "w", encoding="utf-8") as f:
            f.write("\n".join(str(c) for c in Tp.all_coeffs()) + "\n")
        mark(f"p={p} T_V={Tp.degree(V)} factors={fac_deg} {time.time()-t1:.1f}s")
    except Exception as e:
        Tmod[str(p)] = {"error": f"{type(e).__name__}: {e}", "time": round(time.time()-t1, 1)}
        mark(f"p={p} FAIL {type(e).__name__}: {e}")
v_elim["T_modp"] = Tmod

# 4c. QQ T=Res_t(Pt,K)：R9 记录爆炸，本轮不强行计算
v_elim["T_QQ"] = {"skipped": "K deg_t=101/deg_V=6（44KB）；Res_t(Pt,K) 符号结式在 R9 超阈值爆炸，"
                            "本轮不强行计算；次数上界由模 p 步与塔次数给出。"}
v_elim["T_modp_note"] = ("p=7 探针：K_p 非零但 Res_t(Pt,K) 恒零（Pt_p 与 K_p 退化共因子，坏约化）；"
                         "p=163 非退化，T_V=258。")
OUT["v_elim"] = v_elim

# ============ 5. xA 侧 ============
mark("xA 侧：48 二元因子复核 + 降模消 t")
xA_side = {}
g48txt = open(os.path.join(_R9, "xA48_bivariate.txt"), encoding="utf-8").read().splitlines()[1]
g48 = sp.sympify(g48txt)
G48 = sp.Poly(g48, xA, t)
xA_star, t_star, s_star = hp[xA], hp[t], hp[s]
g48_res = abs(sp.N(g48.subs({xA: xA_star, t: t_star, s: s_star}), 100))
xA_side["g48"] = {"deg_xA": int(G48.degree(xA)), "deg_t": int(G48.degree(t)),
                  "bytes": len(g48txt), "resid_100digit": float(g48_res)}
ff48 = sp.factor_list(g48, domain=sp.QQ)
xA_side["g48_QQ_factors"] = [(int(sp.Poly(g2, xA).degree()), int(m2)) for g2, m2 in ff48[1]]
mark(f"g48 deg=({G48.degree(xA)},{G48.degree(t)}) resid={mp.nstr(g48_res,3)}")

# 降模消 t：探针 probe_xA.py 在 p=163 上 Res_t(Pt,g48) 超过阈值未返回（>7min），
# 主流程不强行调用（避免阻塞 exit 0）；失败边界如实记录。
t1 = time.time()
xA_side["modp_res_t"] = {
    "p": 163, "status": "not_returned_within_threshold",
    "note": "探针 probe_xA.py：Res_t(Pt,g48) mod 163 未在阈值内返回（g48 deg_xA=48/deg_t=33，耦合强）；"
            "QQ 同向结式 R9 亦记录爆炸。未取得 xA 单变量多项式。",
    "time": round(time.time()-t1, 1)}
mark("xA Res_t 降模步：探针超阈值未返回，记录为失败路线")
OUT["xA_side"] = xA_side

# ============ 6. LLL 数值识别（旁证） ============
mark("LLL 低次整数关系扫描（旁证）")
from fractions import Fraction as F
def _lll(B, delta=F(99, 100)):
    """R8 同款手写 LLL（避免 sympy Matrix.lll 对缩放基的内部断言）。"""
    n = len(B); m = len(B[0])
    B = [[F(x) for x in row] for row in B]
    def gs():
        Bs = []; mu = [[F(0)]*n for _ in range(n)]; nrm = [F(0)]*n
        for i in range(n):
            v = B[i][:]
            for j in range(i):
                mu[i][j] = sum(B[i][k]*Bs[j][k] for k in range(m))/nrm[j]
                v = [v[k]-mu[i][j]*Bs[j][k] for k in range(m)]
            Bs.append(v); nrm[i] = sum(x*x for x in v)
        return Bs, mu, nrm
    Bs, mu, nrm = gs(); k = 1; it = 0
    while k < n and it < 5000:
        it += 1
        for j in range(k-1, -1, -1):
            if abs(mu[k][j]) > F(1, 2):
                num, den = mu[k][j].numerator, mu[k][j].denominator
                qv = (num+den//2)//den if num >= 0 else -((-num+den//2)//den)
                B[k] = [B[k][x]-qv*B[j][x] for x in range(m)]
                Bs, mu, nrm = gs()
        if nrm[k] >= (delta-mu[k][k-1]**2)*nrm[k-1]:
            k += 1
        else:
            B[k], B[k-1] = B[k-1], B[k]; Bs, mu, nrm = gs(); k = max(k-1, 1)
    return [[int(x) for x in row] for row in B]

def lll_scan(x, dmax=8):
    scale = mp.mpf(10**40)
    out = []
    for d in range(1, dmax+1):
        rows = []
        for i in range(d+1):
            row = [0]*(d+1) + [int(mp.mpf(x**i)*scale)]
            row[i] = 1; rows.append(row)
        try:
            red = _lll(rows)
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

# ============ 7. 次数界 / 代数几何 ============
mark("次数界与代数几何描述")
OUT["degree_bounds"] = {
    "Pt_degree": 43, "Ps_degree": 43,
    "K_deg_V": int(Kp.degree(V)),
    "upper_degree_V": 43 * int(Kp.degree(V)),
    "note": ("Pt* 不可约 43 次 ⇒ [Q(t*):Q]=43；K(t*,V*)=0 且 deg_V K=6 ⇒ "
             "[Q(t*,V*):Q(t*)]≤6，故 deg(V*)≤43·6=258。"
             "若 V*∈Q(t*)：因 43 为素数，deg(V*)∈{1,43}；否则 Q(t*)∩Q(V*)=Q。"),
    "modp_T_degree_163": Tmod.get("163", {}).get("deg_V"),
    "modp_T_degenerate_7": Tmod.get("7", {}).get("degenerate"),
}
OUT["algebraic_geometry"] = {
    "symmetry": ("S3 置换对称：A 世界 (xA,xA,xA) 对角 stratum；B 世界 (t,t,s) 的 p2/p3 为 S3 置换。"
                 "R8 27 起点聚类得 1 个对称代表驻点，其 S3 轨道为同构解支（数值诊断，非区间认证）。"),
    "multistart_r8": jr8["multistart"],
}

OUT["elapsed_s"] = round(time.time()-T0, 1)
json.dump(OUT, open(os.path.join(_HERE, "vseq_r10.json"), "w", encoding="utf-8"), indent=1)
mark(f"完成，总耗时 {OUT['elapsed_s']}s；json 已写")
