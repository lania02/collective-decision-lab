"""Independent finite audit by exterior angles. Requires python-flint 0.9.0.

Only one face per latitude band is needed. The other faces are exact
quarter-turns. No dependency on the manuscript's interval or area modules.
"""
from flint import arb, ctx


def require(ok, details):
    if not ok:
        raise ArithmeticError(details)


def vertex(n, band, i, j):
    # Inverse HEALPix projection at an integer node of a base diamond.
    s = (2+band)*n-i-j
    k = min(s, 4*n-s, n)
    if not k:
        return arb(0), arb(0), arb(1 if s == 0 else -1)
    if k < n:
        z = (1-arb(k*k)/(3*n*n))*(1 if s < n else -1)
    else:
        z = arb(2*(2*n-s))/(3*n)
    radius = (1-z*z).sqrt()
    angle = (1-band % 2 + arb(i-j)/k)*arb.pi()/4
    sn, cs = angle.sin_cos()
    return radius*cs, radius*sn, z


def dot(a, b):
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return y*w-z*v, z*u-x*w, x*v-y*u


def excess(corners):
    # Signed turns of edge normals about each intervening vertex.
    normals = [cross(corners[i-1], v) for i, v in enumerate(corners)]
    total = arb(0)
    for i, v in enumerate(corners):
        a, b = normals[i], normals[(i+1) % 4]
        sine = dot(v, cross(a, b))
        require(sine > 0, ("nonpositive turn", corners))
        total += arb.atan2(sine, dot(a, b))
    g = 2*arb.pi()-total
    require(g > 0 and g < 2*arb.pi(), ("orientation", g))
    return g


def cells(n):
    for b in range(3):
        p = [[vertex(n, b, i, j) for j in range(n+1)] for i in range(n+1)]
        for i in range(n):
            for j in range(n):
                g = excess((p[i+1][j+1], p[i][j+1], p[i][j], p[i+1][j]))
                # Label only after evaluating the area. Second entry is
                # the unsigned offset in units of a half cell.
                r = (2+b)*n-i-j-1
                k = min(r, 4*n-r)
                key = k, abs(i-j) if k <= n else 0
                yield key, g*(3*n*n)/arb.pi()-1


def leader(groups, absolute=True, exclude=()):
    items = {k: abs(x) if absolute else x
             for k, x in groups.items() if k not in exclude}
    best = max(items, key=lambda k: items[k].lower())
    require(all(items[best] > v for k, v in items.items() if k != best),
            ("unresolved ranking", best))
    return best


def audit(n):
    classes, multiplicity = {}, {}
    threshold = arb(1)/100
    over, total = {}, arb(0)
    low, high_count, near = 0, 0, 0
    for k, e in cells(n):
        total += e
        multiplicity[k] = multiplicity.get(k, 0)+4
        # Union rather than intersection keeps all independently computed balls.
        classes[k] = classes[k].union(e) if k in classes else e
        require(abs(e) > threshold or abs(e) < threshold, ("threshold", n, k))
        if n == 4:
            low += 4*int(e < -threshold)
            high_count += 4*int(e > threshold)
        if n == 24:
            test = arb(99)/10000
            require(abs(e) > test or abs(e) < test, ("near", k))
            near += 4*int(abs(e) > test)
        if abs(e) > threshold:
            over[k] = over.get(k, 0)+4
    require(total.contains(0) and abs(total) < arb("1e-23"), ("closure", n, total))
    require(sum(multiplicity.values()) == 12*n*n, ("population", n))
    for (k, d), count in multiplicity.items():
        expected = (16 if d else 8) if k <= n else (4*n if k == 2*n else 8*n)
        require(count == expected, ("multiplicity", n, k, d, count))
        require(classes[k, d].rad() < arb("1e-25"), ("symmetry", n, k, d))
    first = leader(classes)
    high = leader(classes, absolute=False)
    pole = (1, 0)
    other = leader(classes, exclude=(pole,))
    # Predictions enter only here.
    require(first == ((2, 0) if n == 1 else pole), ("first", n, first))
    require(high == ((n+1, 0) if n <= 3 else (3, 2)), ("high", n, high))
    target = (n+1, 0) if n <= 2 else ((n, (n-1) % 2) if n <= 21 else (3, 0))
    require(other == target, ("excluding poles", n, other))
    require(classes[pole] < 0 < classes[high], ("sign", n))
    if n >= 24:
        require(over == {pole: 8, (3, 0): 8} and classes[3, 0] < 0, ("over", n))
    else:
        require(sum(over.values()) != 16, ("premature", n))
    if n == 4:
        require((low, high_count) == (40, 144), ("one-sided counts", low, high_count))
        print("N=4 above 1%: 40 deficits and 144 excesses")
    if n == 24:
        require(near == 32, ("sensitivity at 0.99%", near))
        print("N=24 above 0.99%: 32, above 1%: 16")
    if n in (1, 2, 3, 4, 21, 22, 23, 24, 63):
        print(n, first, high, other, sum(over.values()), abs(classes[first]).str(12))
    return len(classes), sum(over.values())


if __name__ == "__main__":
    ctx.prec = 160
    print("N  maximum  positive  off-pole  count>1%  max |e|")
    checks = [audit(n) for n in range(1, 64)]
    print("Counts through 23:", [m for k, m in checks[:23]])
    print("PASS:", sum(k for k, m in checks), "classes,",
          sum(3*n*n for n in range(1, 64)), "cells before quarter-turns")
