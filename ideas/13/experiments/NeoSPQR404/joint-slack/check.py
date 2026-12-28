"""Check rational charges and the joint bound. Python 3.12, no input files."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import prod
import sys


def local():
    x = Q(3, 8)
    y = Q(7, 16)
    # Base and incremental receiver costs, in units of the integer certificate.
    assert 116-232*x-25 == 4
    assert 116-464*x+768*x*x-50 == 0
    assert x*(768*(1-(1-x)**2)-232)-25 >= 32
    assert 116-232*y == Q(29, 2)
    assert y*(768*x-232) >= Q(29, 2)
    assert 152*x-25 >= 32 and 152*y >= Q(29, 2)
    cost = Q(192, 7)
    price = cost*Q(3, 4)
    assert price == Q(144, 7) and 5*price <= 116
    assert price <= min(25, 32, Q(43, 2))
    for j in range(1, 5):
        p = 1-Q(1, 2**j)
        value = 116*(j+2)-652*p+25*(j==2)+Q(29, 2)*(j==3)
        if j == 2:
            assert value == 0
        elif j >= 4:
            assert value >= cost+2*price and 116*7-652 >= cost+2*price
        else:
            assert value >= cost*p
    assert 116/(768+cost) == Q(7, 48)
    # Recheck the strengthened receiver inequality, including limiting inputs.
    values = [(1-Q(1, 2**k))/2 for k in range(7)]+[Q(1, 2)]
    count = 0
    for d in range(9):
        for row in combinations_with_replacement(values, d):
            union = 1-prod(1-t for t in row)
            for j in range(4):
                m = row.count(x)
                loss = (116*(not j)+536*sum(row)-768*union/(2**j)
                        -25*m-Q(29, 2)*row.count(y))
                assert loss >= 32*max(0, m-2)
                count += 1
    assert count == 51480
    print('receiver cases', count)


def neighbors(par):
    adj = [[] for _ in par]
    for v, u in enumerate(par[1:], 1):
        adj[u].append(v)
        adj[v].append(u)
    return adj


def canonical(par):
    adj = neighbors(par)

    def rooted(v, u):
        return '(' + ''.join(sorted(rooted(i, v) for i in adj[v] if i != u)) + ')'
    return min(rooted(i, -1) for i in range(len(par)))


def direct(par, mask):
    reached = 0
    for bits in range(1 << (len(par)-1)):
        a = mask
        for _ in range(2):
            b = a
            for v, u in enumerate(par[1:], 1):
                edge = (1 << v) | (1 << u)
                if bits >> (v-1) & 1 and a & edge:
                    b |= edge
            a = b
        reached += a.bit_count()
    return reached


def scan(par):
    n = len(par)
    adj = neighbors(par)
    groups = {}
    best = (0, 0, 0)
    for mask in range(1 << n):
        seeds = [(mask >> i) & 1 for i in range(n)]
        j = [sum(seeds[u] for u in row) for row in adj]
        hist = tuple(sorted((seeds[v], len(row), j[v])
                            for v, row in enumerate(adj)))
        # Exact inactive count times 2^(n-1). Disjoint incident edge sets.
        missed = 0
        for v, row in enumerate(adj):
            if seeds[v]:
                continue
            sel = [j[u] for u in row if not seeds[u] and j[u]]
            left = n-1-j[v]-sum(sel)-len(sel)
            missed += prod((1 << a)+1 for a in sel) << left
        if n <= 7:
            assert missed + direct(par, mask) == n << (n-1)
        if hist not in groups:
            groups[hist] = [missed, mask, missed, mask]
        g = groups[hist]
        if missed < g[0]:
            g[:2] = missed, mask
        if missed > g[2]:
            g[2:] = missed, mask
        best = max(best, (g[2]-g[0], g[1], g[3]))
    gap, a, b = best
    return gap, a, b


def all_trees(limit):
    """Generate by leaf extension and deduplicate by canonical rooted words."""
    trees = [(-1,)]
    for n, expected in enumerate((1, 1, 2, 3, 6, 11, 23, 47, 106, 235), 2):
        if n > limit:
            break
        trees = {canonical(t+(i,)): t+(i,) for t in trees for i in range(n-1)}.values()
        assert len(trees) == expected
        for par in trees:
            yield par


def finite():
    cases = 0
    for par in all_trees(11):
        n = len(par)
        gap, _, _ = scan(par)
        assert Q(gap, 1 << (n-1)) <= min(Q(29*(n-2), 192), Q(7*n, 48)-Q(23, 696))
        cases += 1 << n
    assert cases == 621708
    print('finite layouts', cases)


if __name__ == '__main__':
    if not __debug__:
        sys.exit('Assertions required')
    local()
    finite()
