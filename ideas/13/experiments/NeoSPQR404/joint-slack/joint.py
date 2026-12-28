"""Check joint charges on explicit trees; all quantities rational."""
from fractions import Fraction as Q
from math import prod
from itertools import product
from collections import Counter


def tree(m, k, t, common):
    par = [-1, 0]
    masks = [0, 0]

    def child(parent, mark=None):
        i = len(par)
        par.append(parent)
        if mark is not None:
            masks[mark] |= 1 << i
        return i

    for _ in range(common):
        i = child(0, 0)
        masks[1] |= 1 << i
    for side in (0, 1):
        for _ in range(m):
            v = child(side)
            for _ in range(t if side else 0):
                v = child(v)
            for _ in range(k):
                child(v, side)
    return par, masks


def state(adj, mask):
    s = {i for i in range(len(adj)) if mask >> i & 1}
    j = [len(row & s) for row in adj]
    hist = Counter((i in s, len(row), j[i]) for i, row in enumerate(adj))
    U = R = X = 0
    for i, row in enumerate(adj):
        if i in s:
            continue
        x = [(1-Q(1, 2**j[v]))/2 for v in row-s]
        r = (1-prod(1-y for y in x))*Q(1, 2**j[i])
        R += r
        U += sum(x)
        X += 116*(not j[i])+536*sum(x)-768*r-25*x.count(Q(3, 8))-Q(29, 2)*x.count(Q(7, 16))
    return R, U, hist, s, j, X


def check(par, masks):
    n = len(par)
    adj = [set() for _ in par]
    for v, u in enumerate(par[1:], 1):
        adj[v].add(u)
        adj[u].add(v)
    a, b = (state(adj, x) for x in masks)
    if a[0] < b[0]:
        a, b = b, a
    assert a[1:3] == b[1:3]
    R, U, _, s, j, _ = b
    delta, X = a[0]-R, a[-1]
    root = next(v for v in sorted(s) if adj[v]-s)
    order = [root]
    father = {root:-1}
    for u in order:
        for v in adj[u]-{father[u]}:
            father[v] = u
            order.append(v)
    T = [v for v in order if v not in s and father[v] not in s and j[v]]
    M = sum(j[v]==2 for v in T)
    H = sum(j[v]>=4 for v in T)
    w = n-sum(v not in s and j[v]==0 for v in order)-sum(1+j[v] for v in T)
    assert w >= 1+sum(father[v] in s for v in order)
    E = sum(len(adj[v]-s) for v in order if v not in s and j[v]==2)-M
    P = sum(1-Q(1, 2**j[v]) for v in T)
    Y = 652*P-116*len(T)-536*U+768*R
    assert min(X, Y, E) >= 0
    assert M <= 5*w+E+X/32+2*Y/43+2*H
    S = 116*n-768*delta
    C = sum(116*(j[v]+2)-652*(1-Q(1, 2**j[v]))+25*(j[v]==2)+Q(29, 2)*(j[v]==3) for v in T)
    budget = 116*w+25*E+X+Y+C
    assert S >= budget >= Q(192, 7)*P+Q(92, 7)*w >= Q(192, 7)*delta+Q(184, 7)
    assert delta <= min(Q(29*(n-2), 192), Q(7*n, 48)-Q(23, 696))
    return delta/n


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    check([-1, 0, 1], (5, 5))
    params = product((1, 2, 5, 12, 32), range(1, 6), range(4), (0, 1, 3, 7, 12))
    results = [(check(*tree(*p)), p) for p in params]
    print('joint tests', len(results), 'max', max(results))
    # Include internal and overlapping seeds, and unequal pairs of equal score.
    from itertools import combinations
    from collections import defaultdict
    from check import all_trees, neighbors
    pairs = 0
    for tree_par in all_trees(8):
        n = len(tree_par)
        adj = list(map(set, neighbors(tree_par)))
        groups = defaultdict(list)
        for mask in range(1, (1 << n)-1):
            groups[tuple(sorted(state(adj, mask)[2].items()))].append(mask)
        for masks in groups.values():
            for pair in combinations(masks, 2):
                check(tree_par, pair)
                pairs += 1
    assert pairs == 13211
    print('additional same-summary pairs', pairs)
