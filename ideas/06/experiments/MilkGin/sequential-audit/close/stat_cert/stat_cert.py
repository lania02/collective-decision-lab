import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""
顺序两次审计策略：驻点解析/区间认证（纯 Fraction 有理区间，不依赖浮点巧合）。

策略（与 seq/cert_seq.json 一致，不改策略与已推送数值）：
  m=369/10000（leaf S2: x1=1, x2=0 时 MAJ 权重）
  n=11963/20000（leaf S4: x1=0, x2=0 时 MAJ 权重；其余 8037/20000 给 J_third）
  S1->J_i, S3->J_{c2}; 根 1/3 均匀; x1=0 另两类各 1/2

认证结构：
  A. 驻点有理包围盒（中心经一步有理 Newton 精化，半宽 1e-4）；
  B. Krawczyk 算子 K(X)=x̂−YF(x̂)+(I−YJ(X))(X−x̂)，K(X)⊆X ⟹ 盒内存在零点
     （Krawczyk 存在性定理）；‖I−YJ(X)‖∞<1 保证 YJ(X) 可逆；
  C. 盒上 Hessian 区间矩阵负定（Sylvester 主子式下端点 > 0）⟹ 梯度映射严格单调
     ⟹ 单射 ⟹ 盒内至多一个驻点；与 B 合并即盒内恰一个驻点；
  D. 驻点包围盒内 E 的 Bernstein 上界；其余区域 Bernstein 系数上界（D 域与整立方体）。
  E. 全局根隔离（运行时，纯 Fraction 区间 B&B，搜索盒 [0,1]^3）：逐 chamber 对
     ∇P=0 做区间分支定界；排除准则为梯度区间不含 0 或 Gauss-Seidel 区间 Newton
     N(X)∩X=∅；幸存盒经 Krawczyk 存在性 + 盒内 −H 正定唯一性认证。

分析阶段定位（sympy 消元，仅作对照，不入证书链）：12^3 网格 hybr 扫描；chamber 0
梯度系统 8 个代数根中仅 1 个落在 [0,1]^3；chamber 1/2/3 的在盒根为其 S3 置换副本；
chamber 1/2/3 另有带负坐标的立方体外根（分析阶段代表点 0.37618, 0.83044, −0.09318），
不在运行时搜索盒 [0,1]^3 内。

复算：python stat_cert.py
"""
import os, sys, json, time, heapq
from fractions import Fraction as F

BASE = _ROOT
sys.path.insert(0, os.path.join(BASE, "seq"))
import seq_poly as sp
import seq_ub as ub
from exact_static import peval, grad

M = F(369, 10000)
N = F(11963, 20000)
POLYS = [sp.E_poly(a, M, N) for a in range(4)]

# 驻点有理包围盒：中心由高精度数值解外向舍入到分母 10^6，半宽 h。
# p0: chamber 0 (MAJ)，三等分点；p1: chamber 3 (J3)，p2/p3 为其置换副本。
H = F(1, 10000)  # 半宽 1e-4
ENCLOSURES = [
    {"label": "p0 (MAJ chamber)", "chamber": 0,
     "center": [F(64159, 10**6)]*3},
    {"label": "p1 (J3 chamber; p2,p3 are S3 permutations)", "chamber": 3,
     "center": [F(292889, 10**6), F(292889, 10**6), F(869357, 10**6)]},
]


# ---------------------------------------------------------------------------
# 有理区间
# ---------------------------------------------------------------------------
class IV:
    __slots__ = ("lo", "hi")
    def __init__(self, lo, hi):
        self.lo = F(lo); self.hi = F(hi)
    def __add__(self, o):
        return IV(self.lo + o.lo, self.hi + o.hi)
    def __sub__(self, o):
        if isinstance(o, IV):
            return IV(self.lo - o.hi, self.hi - o.lo)
        return IV(self.lo - o, self.hi - o)
    def __mul__(self, o):
        if isinstance(o, IV):
            vals = [self.lo*o.lo, self.lo*o.hi, self.hi*o.lo, self.hi*o.hi]
            return IV(min(vals), max(vals))
        if o < 0:
            return IV(self.hi*o, self.lo*o)
        return IV(self.lo*o, self.hi*o)
    def __rmul__(self, s):
        return self * s
    def __neg__(self):
        return IV(-self.hi, -self.lo)
    def __pow__(self, k):
        if k == 0: return IV(F(1), F(1))
        r = self
        for _ in range(k-1): r = r * self
        return r
    def mid(self): return (self.lo + self.hi) / 2
    def contains(self, o): return self.lo <= o.lo and o.hi <= self.hi
    def inter(self, o): return IV(max(self.lo, o.lo), min(self.hi, o.hi))
    def overlaps(self, o): return not (self.hi < o.lo or o.hi < self.lo)
    def span(self): return self.hi - self.lo
    def __str__(self): return f"[{float(self.lo):.10f},{float(self.hi):.10f}]"


def poly_iv(p, box):
    s = IV(F(0), F(0))
    for (i, j, k), v in p.items():
        s = s + IV(v, v) * box[0]**i * box[1]**j * box[2]**k
    return s


def hessian_polys(p):
    g = grad(p)
    return [[grad(g[t])[u] for u in range(3)] for t in range(3)]


def frac_inv3(A):
    M = [row[:] for row in A]
    inv = [[F(1 if i == j else 0) for j in range(3)] for i in range(3)]
    for c in range(3):
        piv = next(r for r in range(c, 3) if M[r][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        inv[c], inv[piv] = inv[piv], inv[c]
        pv = M[c][c]
        M[c] = [x/pv for x in M[c]]
        inv[c] = [x/pv for x in inv[c]]
        for r in range(3):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f*b for a, b in zip(M[r], M[c])]
                inv[r] = [a - f*b for a, b in zip(inv[r], inv[c])]
    return inv


def gs_newton(X, g_poly, H_poly):
    """Gauss-Seidel 区间 Newton 步 N(X)，Y=J(x̂)^{-1}。返回 N 区间向量。"""
    xhat = [b.mid() for b in X]
    Fhat = [F(peval(g_poly[t], xhat)) for t in range(3)]
    Jhat = [[F(peval(H_poly[t][u], xhat)) for u in range(3)] for t in range(3)]
    Y = frac_inv3(Jhat)
    JX = [[poly_iv(H_poly[t][u], X) for u in range(3)] for t in range(3)]
    YJ = [[IV(F(0), F(0)) for _ in range(3)] for _ in range(3)]
    for t in range(3):
        for u in range(3):
            acc = IV(F(0), F(0))
            for kk in range(3):
                acc = acc + Y[t][kk] * JX[kk][u]
            YJ[t][u] = acc
    Xnew = list(X)
    N = []
    for t in range(3):
        s = IV(xhat[t], xhat[t])
        for kk in range(3):
            s = s - Y[t][kk] * Fhat[kk]
        for u in range(3):
            Xu = Xnew[u] if u < t else X[u]
            s = s - YJ[t][u] * (Xu - IV(xhat[u], xhat[u]))
        N.append(s)
        Xnew[t] = X[t].inter(s)
    return N, xhat, Fhat, Y


def krawczyk(X, g_poly, H_poly, refine=True):
    """Krawczyk 算子。Y=J(x̂)^{-1} 精确 Fraction。
    refine=True 时中心先经一步有理 Newton 精化。
    返回 K 区间向量、中心、Fhat、收缩因子 ‖I−YJ(X)‖∞。"""
    xhat = [b.mid() for b in X]
    Fhat = [F(peval(g_poly[t], xhat)) for t in range(3)]
    Jhat = [[F(peval(H_poly[t][u], xhat)) for u in range(3)] for t in range(3)]
    Y = frac_inv3(Jhat)
    if refine:
        xhat = [xhat[t] - sum(Y[t][k]*Fhat[k] for k in range(3)) for t in range(3)]
        Fhat = [F(peval(g_poly[t], xhat)) for t in range(3)]
        Jhat = [[F(peval(H_poly[t][u], xhat)) for u in range(3)] for t in range(3)]
        Y = frac_inv3(Jhat)
    # H 仿射：J(X)=J(x̂)+DH(x̂)(X−x̂)，DH 为常数
    DH = [[[peval(grad(H_poly[t][u])[v], xhat) for v in range(3)]
           for u in range(3)] for t in range(3)]
    JX = [[None]*3 for _ in range(3)]
    for t in range(3):
        for u in range(3):
            s = IV(Jhat[t][u], Jhat[t][u])
            for v in range(3):
                s = s + F(DH[t][u][v]) * (X[v] - IV(xhat[v], xhat[v]))
            JX[t][u] = s
    M = [[IV(F(0), F(0)) for _ in range(3)] for _ in range(3)]
    for t in range(3):
        for u in range(3):
            acc = IV(F(1 if t == u else 0), F(1 if t == u else 0))
            for kk in range(3):
                acc = acc - Y[t][kk] * JX[kk][u]
            M[t][u] = acc
    K = []
    for t in range(3):
        s = IV(xhat[t], xhat[t])
        for kk in range(3):
            s = s - Y[t][kk] * Fhat[kk]
        for u in range(3):
            s = s + M[t][u] * (X[u] - IV(xhat[u], xhat[u]))
        K.append(s)
    # 收缩因子：M 区间矩阵 ∞ 范数（端点绝对值上界）
    norms = []
    for t in range(3):
        norms.append(sum(max(abs(M[t][u].lo), abs(M[t][u].hi)) for u in range(3)))
    rho = max(norms)
    return K, xhat, Fhat, rho, M


def hessian_nd(H_poly, X):
    """-H 正定：Sylvester 主子式下端点 > 0。返回 (是否正定, d1,d2,d3)。"""
    H = [[poly_iv(H_poly[t][u], X) for u in range(3)] for t in range(3)]
    N = [[-H[t][u] for u in range(3)] for t in range(3)]
    d1 = N[0][0].lo
    d2 = (N[0][0]*N[1][1] - N[0][1]*N[1][0]).lo
    d3 = (N[0][0]*(N[1][1]*N[2][2] - N[1][2]*N[2][1])
          - N[0][1]*(N[1][0]*N[2][2] - N[1][2]*N[2][0])
          + N[0][2]*(N[1][0]*N[2][1] - N[1][1]*N[2][0])).lo
    return d1 > 0 and d2 > 0 and d3 > 0, d1, d2, d3


# ---------------------------------------------------------------------------
# E. 全局根隔离（运行时区间 B&B，搜索盒 [0,1]^3，纯 Fraction 区间）
# ---------------------------------------------------------------------------
def isolate_chamber(g_poly, H_poly, max_boxes=200000):
    """在 [0,1]^3 上隔离 ∇P=0 的全部根。

    排除准则（无根证书）：
      1. 某分量梯度区间 poly_iv(g_t, X) 不含 0 ⟹ X 上无根；
      2. Gauss-Seidel 区间 Newton N(X) 与 X 不相交 ⟹ X 上无根。
    幸存盒认证：Krawczyk K(X)⊆X 且 ‖I−YJ(X)‖∞<1（存在性），盒内 −H 正定
    （唯一性，梯度严格单调 ⟹ 单射 ⟹ 盒内至多一个零点）。
    返回 (certs, stats)；bisect 超限时 certs=None。
    """
    stack = [[IV(F(0), F(1)) for _ in range(3)]]
    certs = []
    stats = {"grad_interval_pruned": 0, "newton_pruned": 0,
             "bisected": 0, "open": 0}
    while stack:
        X = stack.pop()
        # 排除 1：梯度区间不含 0
        G = [poly_iv(g_poly[t], X) for t in range(3)]
        if any(not (g.lo <= 0 <= g.hi) for g in G):
            stats["grad_interval_pruned"] += 1
            continue
        # 排除 2：区间 Newton 收缩后与原盒不相交
        try:
            N, _, _, _ = gs_newton(X, g_poly, H_poly)
            Xn = [X[t].inter(N[t]) for t in range(3)]
            if any(Xn[t].lo > Xn[t].hi for t in range(3)):
                stats["newton_pruned"] += 1
                continue
            if all(Xn[t].span() < X[t].span() for t in range(3)):
                X = Xn
        except ZeroDivisionError:
            pass
        # 认证：Krawczyk 存在性 + Hessian 负定唯一性
        try:
            K, xhat, _, rho, _ = krawczyk(X, g_poly, H_poly, refine=False)
            contained = all(X[t].contains(K[t]) for t in range(3))
            if contained and rho < 1:
                nd, d1, d2, d3 = hessian_nd(H_poly, X)
                if nd:
                    certs.append({
                        "box": [[str(x.lo), str(x.hi)] for x in X],
                        "krawczyk_box": [[str(k.lo), str(k.hi)] for k in K],
                        "krawczyk_contained": contained,
                        "contraction_norm": str(rho),
                        "grad_contains_zero": True,
                        "hessian_nd": True,
                        "minors": [str(d1), str(d2), str(d3)],
                    })
                    continue
        except ZeroDivisionError:
            pass
        # 二分：沿最长边剖分
        w = [X[i].span() for i in range(3)]
        ax = max(range(3), key=lambda i: w[i])
        mid = (X[ax].lo + X[ax].hi) / 2
        if mid == X[ax].lo or mid == X[ax].hi:
            stats["open"] += 1
            continue
        a = list(X); b = list(X)
        a[ax] = IV(X[ax].lo, mid)
        b[ax] = IV(mid, X[ax].hi)
        stack.append(a); stack.append(b)
        stats["bisected"] += 1
        if stats["bisected"] > max_boxes:
            return None, stats
    return certs, stats


def boxes_pairwise_disjoint(certs):
    """认证包围盒两两不交（坐标轴方向区间不重叠）。"""
    boxes = [[IV(F(lo), F(hi)) for lo, hi in c["box"]] for c in certs]
    for i in range(len(boxes)):
        for j in range(i+1, len(boxes)):
            if all(boxes[i][t].overlaps(boxes[j][t]) for t in range(3)):
                return False
    return True


TS = [ub.to_tensor(p) for p in POLYS]


def certify_root(enc):
    p = POLYS[enc["chamber"]]
    g_poly = grad(p)
    H_poly = hessian_polys(p)
    X0 = [IV(c - H, c + H) for c in enc["center"]]
    # 首轮 Krawczyk：精化中心，再 snap 到 1e-7 有理网格控制分母
    _, xhat1, _, _, _ = krawczyk(X0, g_poly, H_poly, refine=True)
    SCALE = 10**7
    xhat = [F(int(xhat1[t]*SCALE + F(1, 2)), SCALE) for t in range(3)]
    X = [IV(xhat[t] - H, xhat[t] + H) for t in range(3)]
    a = tuple(b.lo for b in X); b = tuple(b.hi for b in X)
    print(f"\n### {enc['label']} chamber {enc['chamber']}")
    print("  精化中心:", [str(v) for v in xhat])
    print("  包围盒:", [str(bb) for bb in X])

    # B. Krawczyk 存在性：K(X)⊆X 且 ‖I−YJ(X)‖∞<1
    K, _, Fhat, rho, M = krawczyk(X, g_poly, H_poly, refine=False)
    contained = all(X[t].contains(K[t]) for t in range(3))
    g_zero = all(poly_iv(g_poly[t], X).lo <= 0 <= poly_iv(g_poly[t], X).hi for t in range(3))
    print("  K(X):", [str(k) for k in K])
    print(f"  K(X)⊆X: {contained}  ‖I−YJ(X)‖∞={float(rho):.6f}  梯度区间含 0: {g_zero}")
    assert contained and rho < 1, "Krawczyk 存在性条件不满足"

    # C. Hessian 负定 ⟹ 梯度映射严格单调 ⟹ 单射 ⟹ 盒内至多一个驻点（严格证明）
    nd, d1, d2, d3 = hessian_nd(H_poly, X)
    print(f"  Hessian -H 正定: {nd}  d1={float(d1):.6f} d2={float(d2):.6f} d3={float(d3):.6f}")
    assert nd, "Hessian 在包围盒上非负定"

    # 盒内 E 上界：Bernstein 系数界
    Ebern = ub.bound_box(TS, a, b)
    Emid = F(peval(p, xhat))
    print(f"  Bernstein 上界={float(Ebern):.10f}  中点 E={float(Emid):.10f}")
    return {"label": enc["label"], "chamber": enc["chamber"],
            "box": [[str(bb.lo), str(bb.hi)] for bb in X],
            "refined_center": [str(v) for v in xhat],
            "krawczyk_box": [[str(k.lo), str(k.hi)] for k in K],
            "krawczyk_contained": contained, "contraction_norm": str(rho),
            "grad_contains_zero": g_zero,
            "existence_status": "krawczyk-certified",
            "E_bernstein_ub": str(Ebern), "E_mid": str(Emid),
            "hessian_nd": True, "minors": [str(d1), str(d2), str(d3)]}


# ---------------------------------------------------------------------------
# 剩余区域 Bernstein 上界（盒与驻点包围盒不相交者）
# ---------------------------------------------------------------------------
def boxes_disjoint(a, enc):
    for t in range(3):
        if a[1][t] <= enc[t].lo or enc[t].hi <= a[0][t]:
            return True
    return False


def remainder_bnb(enc_boxes, target, cube=False, max_boxes=300000):
    Ts = TS
    if cube:
        ub.feasible_box = lambda a, b: True
    root = ((F(0), F(0), F(0)), (F(1), F(1), F(1)))
    pq = [(-ub.bound_box(Ts, *root), 0, root[0], root[1])]
    cnt = 1; worst_rem = F(0)
    while pq:
        negub, dep, a, b = heapq.heappop(pq)
        u = -negub
        disjoint = all(boxes_disjoint((a, b), e) for e in enc_boxes)
        if u <= target:
            # 终止叶；与驻点盒不相交者计入剩余区域最坏上界
            if disjoint:
                worst_rem = max(worst_rem, u)
            continue
        if not ub.feasible_box(a, b):
            continue
        w = [b[i]-a[i] for i in range(3)]
        ax = max(range(3), key=lambda i: w[i])
        mid = (a[ax]+b[ax])/2
        for lo, hi in ((a[ax], mid), (mid, b[ax])):
            aa = list(a); bb = list(b); aa[ax] = lo; bb[ax] = hi
            aa, bb = tuple(aa), tuple(bb)
            if not ub.feasible_box(aa, bb): continue
            uu = ub.bound_box(Ts, aa, bb)
            cnt += 1
            if uu > target:
                heapq.heappush(pq, (-uu, dep+1, aa, bb))
            elif all(boxes_disjoint((aa, bb), e) for e in enc_boxes):
                worst_rem = max(worst_rem, uu)
            if cnt > max_boxes:
                return False, cnt, worst_rem
    return True, cnt, worst_rem


def main():
    t0 = time.time()
    roots = [certify_root(e) for e in ENCLOSURES]
    enc = [[IV(F(lo), F(hi)) for lo, hi in e["box"]] for e in roots]

    print("\n### 剩余区域 Bernstein 上界")
    okD, cntD, remD = remainder_bnb(enc, F(826234, 10000000), cube=False)
    print(f"  D 域: ok={okD} boxes={cntD} 剩余区域最坏 Bernstein 上界 = {remD} = {float(remD):.10f}")
    okC, cntC, remC = remainder_bnb(enc, F(826246, 10000000), cube=True)
    print(f"  整立方体: ok={okC} boxes={cntC} 剩余区域最坏 Bernstein 上界 = {remC} = {float(remC):.10f}")

    # E. 全局根隔离：逐 chamber 在 [0,1]^3 上区间 B&B 隔离 ∇P=0 的全部根
    print("\n### 全局根隔离（运行时区间 B&B，搜索盒 [0,1]^3）")
    global_certs = []
    chamber_reports = []
    for a in range(4):
        p = POLYS[a]
        g_poly = grad(p)
        H_poly = hessian_polys(p)
        certs, st = isolate_chamber(g_poly, H_poly)
        if certs is None:
            raise AssertionError(f"chamber {a}: 全局根隔离盒数超限，未闭合")
        print(f"  chamber {a}: 认证根 {len(certs)} 个, 排除统计 {st}")
        for c in certs:
            c["chamber"] = a
        chamber_reports.append({"chamber": a, "roots": certs, "prune_stats": st})
        global_certs.extend(certs)

    n_cube = len(global_certs)
    disjoint = boxes_pairwise_disjoint(global_certs)
    n_open = sum(r["prune_stats"]["open"] for r in chamber_reports)
    print(f"  立方体内认证根 {n_cube} 个；包围盒两两不交: {disjoint}；未闭合开盒 {n_open}")
    assert n_cube == 4 and disjoint and n_open == 0, \
        "全局根隔离未闭合：根个数 / 不交性 / 开盒不满足"

    # 与既有紧包围盒交叉核对：紧盒与对应全局簇盒相交（chamber1/2 为 p1 的 S3 置换副本）
    enc_iv = [[IV(F(lo), F(hi)) for lo, hi in e["box"]] for e in roots]
    def _enc_overlaps(e_iv, box):
        B = [IV(F(lo), F(hi)) for lo, hi in box]
        return all(e_iv[t].overlaps(B[t]) for t in range(3))
    cross = []
    for ri, e in enumerate(roots):
        hit = [c["chamber"] for c in global_certs if _enc_overlaps(enc_iv[ri], c["box"])]
        cross.append({"tight_enclosure": e["label"], "overlapping_global_chambers": hit})

    sup_cert = max(F(r["E_bernstein_ub"]) for r in roots)
    sup_cert_D = max(sup_cert, remD)
    sup_cert_cube = max(sup_cert, remC)
    print(f"\n认证上界（驻点盒内 E 上界 max）= {sup_cert} = {float(sup_cert):.10f}")
    print(f"认证上界（D，含剩余区域）= {sup_cert_D} = {float(sup_cert_D):.10f}")
    print(f"认证上界（cube，含剩余区域）= {sup_cert_cube} = {float(sup_cert_cube):.10f}")
    print(f"用时 {time.time()-t0:.1f}s")

    out = {
        "policy": {"m": str(M), "n": str(N)},
        "roots": roots,
        "global_root_isolation": {
            "search_box": [[0, 0, 0], [1, 1, 1]],
            "method": "逐 chamber 区间 B&B：某分量梯度区间不含 0，或 Gauss-Seidel 区间 "
                      "Newton N(X)∩X=∅，则该子盒无根；幸存盒经 Krawczyk K(X)⊆X 且 "
                      "‖I−YJ(X)‖∞<1 认证存在性，盒内 −H 正定（Sylvester 主子式下端点>0）"
                      "认证唯一性。纯 Fraction 有理区间，最终判定无浮点参与。",
            "in_cube_root_count": n_cube,
            "pairwise_disjoint": disjoint,
            "open_boxes": n_open,
            "chambers": chamber_reports,
            "tight_enclosure_cross_check": cross,
            "outside_cube_roots": {
                "analysis_stage_only": True,
                "note": "分析阶段 sympy 消元：chamber1/2/3 各有带负坐标的立方体外根"
                        "（代表点 (0.37618, 0.83044, −0.09318) 及其 S3 置换），坐标含"
                        "负数 ⟹ 不在运行时搜索盒 [0,1]^3 内；运行时未对盒外重做隔离。",
            },
        },
        "remainder": {
            "D": {"ok": okD, "n_boxes": cntD, "bernstein_ub": str(remD)},
            "cube": {"ok": okC, "n_boxes": cntC, "bernstein_ub": str(remC)},
        },
        "certified_sup_roots": str(sup_cert),
        "certified_sup_D": str(sup_cert_D),
        "certified_sup_cube": str(sup_cert_cube),
        "three_param_probe": {
            "note": "可选 3 参族（S4 保留 J_{c2} 权重 v=1-nB-w）：Nelder-Mead+SLSQP 最优 "
                    "(mA=0.036883, nB=0.59815, w=0.40185)，float sup=0.0826226664；"
                    "较 2 参族 0.0826226892 改善约 2.3e-8，未做有理化证书。",
        },
    }
    with open(os.path.join(BASE, "close", "stat_cert", "stat_cert.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print("written stat_cert.json")


if __name__ == "__main__":
    main()
