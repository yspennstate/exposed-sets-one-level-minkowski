"""Exact checks of the two planar examples and the tilt remark.

Standard library only; every number is a Fraction. Run: python check_examples.py

The planar sets are finite unions of axis-parallel boxes (a point is a box),
so a horizontal section of B + sK is an interval that can be written down
exactly. A + sK is convex when, at every height, the union of the section
intervals of its pieces equals the section of conv(A) + sK. Between the
heights where some interval endpoint changes slope or two endpoints cross,
the comparison does not change, so the heights tested below (those
breakpoints and crossings, midpoints between them, and points just inside
each gap) decide it.
"""
from fractions import Fraction as F


def union_covers(intervals, target):
    lo, hi = target
    if lo > hi:
        return True
    ivs = sorted(i for i in intervals if i[0] <= i[1])
    cur = lo
    for a, b in ivs:
        if a > cur:
            return False
        cur = max(cur, b)
        if cur >= hi:
            return True
    return cur >= hi


# ---- sections of box + sK -------------------------------------------------

def sec_box_square(box, s, y):
    """Section at height y of box + s[-1,1]^2."""
    (a, b), (c, d) = box
    if c - s <= y <= d + s:
        return (a - s, b + s)
    return (F(1), F(0))


def sec_box_triangle(box, s, y):
    """Section at height y of box + s*conv{(0,0),(1,0),(0,1)}."""
    (a, b), (c, d) = box
    if s == 0:
        return (a, b) if c <= y <= d else (F(1), F(0))
    k2min = max(F(0), (y - d) / s)
    k2max = min(F(1), (y - c) / s)
    if k2min > k2max:
        return (F(1), F(0))
    return (a, b + s * (1 - k2min))


def convex_at(pieces, hull, s, sec, heights):
    for y in heights:
        target = sec(hull, s, y)
        if target[0] > target[1]:
            continue
        if not union_covers([sec(p, s, y) for p in pieces], target):
            return False, y
    return True, None


def hull_covered(pieces, hull, r, sec, heights):
    """Is the box `hull` contained in (union of pieces) + rK?"""
    (a, b), (c, d) = hull
    for y in heights:
        if c <= y <= d:
            if not union_covers([sec(p, r, y) for p in pieces], (a, b)):
                return False
    return True


def shift(pieces, dx, dy):
    return [((a + dx, b + dx), (c + dy, d + dy)) for (a, b), (c, d) in pieces]


def heights_for(breaks):
    breaks = sorted(set(breaks))
    hs = list(breaks)
    for u, v in zip(breaks, breaks[1:]):
        hs += [u + (v - u) / 1000, (u + v) / 2, v - (v - u) / 1000]
    return hs


def check_box(eps):
    pieces = [((F(-1), F(1)), (F(-1), -eps)),
              ((F(-1), F(-1)), (F(0), F(0))),
              ((F(1), F(1)), (F(0), F(0)))]
    hull = ((F(-1), F(1)), (F(-1), F(0)))

    def ok(s):
        br = [y + sg * s for y in (F(-1), -eps, F(0)) for sg in (-1, 1)]
        return convex_at(pieces, hull, s, sec_box_square, heights_for(br))[0]

    assert ok(F(1)), "box: A+K should be convex"
    assert not ok(F(1) - F(1, 10**6)), "box: A+(1-1e-6)K should not be convex"
    # R0 = eps: C is inside A + eps K* and not inside A + (eps - 1e-6) K*
    # (K* = K, the square being centred at 0).
    def cov(r):
        br = [y + sg * r for y in (F(-1), -eps, F(0)) for sg in (-1, 1)] + [F(-1), F(0)]
        return hull_covered(pieces, hull, r, sec_box_square, heights_for(br))
    assert cov(eps) and not cov(eps - F(1, 10**6)), "box: R0 should be eps"
    # R1 = 1: direction (0,1) exposes {(-1,0),(1,0)} against the face
    # [-1,1]x{1} of half-length 1; the midpoint needs radius 1.
    # Directions (+-1,0): gap eps against a face of half-length 1.
    assert eps / 2 <= 1
    print(f"box, eps={eps}: threshold 1 (A+K convex, A+(1-1e-6)K not), R0={eps}, R1=1")


def check_triangle(e):
    pieces = [((F(0), F(1)), (e, F(1))),
              ((F(1), F(1)), (F(0), F(1))),
              ((F(0), F(0)), (F(0), F(0)))]
    hull = ((F(0), F(1)), (F(0), F(1)))

    def ok(s):
        br = [y + sg for y in (F(0), e, F(1)) for sg in (F(0), s)]
        # Right endpoints are b+s (below d) or b+s+d-y (above d); left ends are
        # constants a. Coverage can change where a sloped endpoint meets a
        # constant one, so add every such crossing height.
        consts = [p[0][0] for p in pieces] + [p[0][1] + s for p in pieces]
        sloped = [p[0][1] + s + p[1][1] for p in pieces]
        br += [k1 - k2 for k1 in sloped for k2 in consts]
        br = [y for y in br if F(-1) <= y <= 2 + s]
        return convex_at(pieces, hull, s, sec_box_triangle, heights_for(br))[0]

    thr = 1 + e
    assert ok(thr), "triangle: A+(1+e)K should be convex"
    assert not ok(thr - F(1, 10**6)), "triangle: below 1+e should not be convex"
    # R0 <= 3e: (x,y)-(x,e) = (0,y-e) = 3(e-y)(k-g) with g=(1/3,1/3), k=(1/3,0) in K.
    # A + rK* = (A - r g) + rK with g = (1/3, 1/3); check C inside it at r = 3e.
    def cov(r):
        sh = shift(pieces, -r / 3, -r / 3)
        br = [y + sg for y in (F(0), e, F(1)) for sg in (F(0), r)]
        br = [y - r / 3 for y in br] + [F(0), F(1)]
        consts = [p[0][0] for p in sh] + [p[0][1] + r for p in sh]
        sloped = [p[0][1] + r + p[1][1] for p in sh]
        br += [k1 - k2 for k1 in sloped for k2 in consts]
        return hull_covered(sh, hull, r, sec_box_triangle, heights_for(br))
    assert cov(3 * e), "triangle: C should lie in A + 3e K*"
    # M = 1/2: direction (0,-1), gap 1 against a face of length 1 -> 1/(2*1).
    M = F(1, 2)
    m, n = 2, 2
    bound = (m + 1) * 2 * M  # (m+1) n! M with n! = 2
    print(f"triangle, e={e}: threshold {thr} (convex at 1+e, not just below), "
          f"R0<=3e={3*e}, R1=1, M={M}, (m+1)n!M={bound}")


def check_tilt(am, ap):
    """Arcs (sigma, s, -a_sigma s^2), sigma=-1 uses am, sigma=+1 uses ap."""
    b = (1 / am - 1 / ap) / 8
    for t in (F(1, 10), F(1, 100), F(1, 1000)):
        vals = {}
        for sg, a in ((-1, am), (1, ap)):
            s = t / (2 * a)
            assert 0 <= s <= 1
            vals[sg] = sg * b * t * t + t * s - a * s * s
        assert vals[-1] == vals[1], "tilt: arc maxima should tie"
        assert vals[1] > abs(b) * t * t, "tilt: arcs should beat the rectangle"
        # straight tilt (b = 0): the maxima differ unless am == ap
        straight = {sg: t * t / (4 * a) for sg, a in ((-1, am), (1, ap))}
        assert (straight[-1] == straight[1]) == (am == ap)
    print(f"tilt, a_-={am}, a_+={ap}: b={b}, arc maxima tie and exceed |b|t^2; straight tilt does not tie")


if __name__ == "__main__":
    for eps in (F(1), F(1, 2), F(1, 10), F(1, 1000)):
        check_box(eps)
    for e in (F(1, 3), F(1, 5), F(1, 100)):
        check_triangle(e)
    check_tilt(F(1), F(2))
    check_tilt(F(3), F(1, 2))
    print("all checks passed")
