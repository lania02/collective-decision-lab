"""Independent full-grid test with astropy-healpix step=1 (optional).

Run in an environment with numpy and astropy-healpix. Use the polar
diagonal instead of verify.py's common-latitude diagonal.
"""
from pathlib import Path
import sys

import numpy as np
from astropy_healpix import HEALPix

sys.path.insert(0, str(Path(__file__).resolve().parent))
import area


def triangle(u, v, w):
    def dot(a, b):
        return (a*b).sum(axis=-1)
    numer = dot(u, np.cross(v-u, w-u))
    denom = 1+dot(u, v)+dot(v, w)+dot(w, u)
    if not np.all(denom > 0):
        raise ArithmeticError("triangle denominator")
    return 2*np.arctan2(numer, denom)


def astropy_errors(n):
    hp = HEALPix(nside=n, order="ring")
    for start in range(0, hp.npix, 32768):
        index = np.arange(start, min(start+32768, hp.npix))
        lon, lat = hp.boundaries_lonlat(index, step=1)
        p, l = lon.rad, lat.rad
        points = np.stack((np.cos(l)*np.cos(p), np.cos(l)*np.sin(p), np.sin(l)), axis=-1)
        north, west, south, east = points.transpose((1, 0, 2))
        g = triangle(north, west, south) + triangle(north, south, east)
        yield abs(g)*(3*n*n/np.pi)-1


def predicted(n):
    for r in range(1, 4*n):
        k = min(r, 4*n-r)
        if k <= n:
            sector = [area.area_error(n, r, j) for j in range(k)]
            yield np.tile(sector, 4)
        else:
            yield np.full(4*n, area.area_error(n, r))


def crosscheck(n, tolerance=2e-11):
    data = np.concatenate(list(astropy_errors(n)))
    model = np.concatenate(list(predicted(n)))
    diff = np.max(abs(data-model))
    high = abs(data).max()
    winners = np.flatnonzero(high-abs(data) < tolerance)
    target = (np.arange(4, 8) if n == 1 else
              np.r_[0:4, (12*n*n-4):(12*n*n)])
    count = np.count_nonzero(abs(data) > .01)
    if not (data.size == 12*n*n and diff < tolerance
            and abs(high-area.maximum(n)) < tolerance
            and np.array_equal(winners, target)
            and (n < 24 or count == 16)
            and abs(data.mean()) < tolerance):
        raise ArithmeticError((n, diff, high, count, winners[:12]))
    print(f"{n:4} {data.size:9} {diff:.3e} {high:.10%} {count:4} {data.mean():+.3e}")
    return data.size


def face_errors(n):
    """Subdivide each of the twelve base diamonds, without RING indexing.

    The diagonal u+v determines the north-south coordinate in the
    HEALPix projection. Divide the transverse coordinate u-v by the
    polar compression factor t to recover the longitude offset.
    """
    u, v = np.mgrid[0:n+1, 0:n+1] / n
    for row in range(3):
        layer = 2+row-u-v
        t = np.minimum(1, np.minimum(layer, 4-layer))
        z = np.where(t < 1, np.sign(2-layer)*(1-t*t/3), (2-layer)*2/3)
        a = np.sqrt(1-z*z)
        offset = (u-v)/np.where(t == 0, 1, t)
        for col in range(4):
            phi = (np.pi/4)*(2*col+1-row%2+offset)
            xyz = np.stack((a*np.cos(phi), a*np.sin(phi), z), axis=-1)
            north, west = xyz[1:, 1:], xyz[:-1, 1:]
            south, east = xyz[:-1, :-1], xyz[1:, :-1]
            g = triangle(north, west, south) + triangle(north, south, east)
            yield abs(g.ravel())*(3*n*n/np.pi)-1


def check_faces():
    worst = 0
    count = 0
    for n in range(1, 64):
        data = np.sort(np.concatenate(list(face_errors(n))))
        model = np.sort(np.concatenate(list(predicted(n))))
        diff = np.max(abs(data-model))
        if not (data.size == 12*n*n and diff < 2e-11 and
                np.count_nonzero(abs(data) > .01) == np.count_nonzero(abs(model) > .01)):
            raise ArithmeticError(("faces", n, diff))
        worst = max(worst, diff)
        count += data.size
    print(f"PASS, 12 faces N=1..63: {count} pixels, sorted sup diff {worst:.3e}")


if __name__ == "__main__":
    print(" N      pixels   sup diff   max abs error   >1%   signed mean")
    print("PASS, pixels checked:", sum(crosscheck(2**k) for k in range(9)))
    check_faces()
