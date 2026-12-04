"""Independent numerical cross-check (Claude, 20 Nov 2026) of Part A for the three non-lattice
fourteen-point sets R14, R15 minus a vertex, R13 plus centre: points q that can be added with at
most one new distance.

Argument used.  Circumradius 1, centre o.  For q != o, a circle about q meets the circumcircle in at
most two points, so each distance from q to the polygon's vertices occurs at most twice.  The vertices
(13 or 14 of them) see q at <= 8 values, so at least five values occur twice.  Two vertices at equal
distance from q put q on their perpendicular bisector, a line through o; two different such lines meet
only at o.  So all pairs share one line l through o and q, and l is the perpendicular bisector of a pair
of vertices of the full regular polygon (R13, R14 or R15): an axis of that polygon.  Put q = t u with u
the unit vector of the axis, t real (t != 0).  Then each old value used by q satisfies
1 + t^2 - 2 t cos(theta_j) = c, a quadratic in t; we take all its real roots for every vertex j and old
squared distance c, and test every root with 60-digit arithmetic.  Also q = o is tested.
This is a numerical cross-check, not part of the proof (the proof uses exact arithmetic, partA.py).
"""
from mpmath import mp, mpf, cos, sin, pi, sqrt, mpc, fabs
mp.dps = 60
TOL = mpf(10) ** -40


def polygon(n, drop=(), centre=False):
    pts = [mpc(cos(2 * pi * k / n), sin(2 * pi * k / n)) for k in range(n) if k not in drop]
    if centre:
        pts.append(mpc(0, 0))
    return pts


def values(pts):
    vals = []
    for i in range(len(pts)):
        for j in range(i):
            d = abs(pts[i] - pts[j]) ** 2
            if not any(fabs(d - v) < TOL for v in vals):
                vals.append(d)
    return sorted(vals)


def check(name, n, drop=(), centre=False):
    S = polygon(n, drop, centre)
    old = values(S)
    assert len(old) == 7, (name, len(old))
    axes = [mpc(cos(pi * k / n), sin(pi * k / n)) for k in range(n)]  # axes of R_n (angles pi k / n)
    cand = [mpc(0, 0)]
    for u in axes:
        for v in S:
            if abs(v) < TOL:
                continue
            ct = (u.real * v.real + u.imag * v.imag)  # cos of the angle between u and v
            for c in old:
                # t^2 - 2 t ct + (1 - c) = 0
                disc = ct * ct - (1 - c)
                if disc < -TOL:
                    continue
                disc = max(disc, mpf(0))
                for t in (ct + sqrt(disc), ct - sqrt(disc)):
                    if fabs(t) > TOL:
                        cand.append(t * u)
    good = []
    for q in cand:
        if any(abs(q - p) < TOL for p in S) or any(abs(q - g) < TOL for g in good):
            continue
        ds = [abs(q - p) ** 2 for p in S]
        new = []
        for d in ds:
            if not any(fabs(d - v) < TOL for v in old) and not any(fabs(d - v) < TOL for v in new):
                new.append(d)
        if len(new) <= 1:
            good.append(q)
    print(name, 'old values', len(old), 'candidates', len(good),
          [(round(float(q.real), 6), round(float(q.imag), 6)) for q in good])
    return good


if __name__ == '__main__':
    check('R14', 14)
    check('R15-v', 15, drop=(0,))
    check('R13+c', 13, centre=True)


def max_extension_numeric(name, n, budget):
    """Largest set of points addable to the regular n-gon with at most `budget` new values
    (60-digit arithmetic; candidates on the axes as above, plus the centre)."""
    S = polygon(n)
    old = values(S)
    axes = [mpc(cos(pi * k / n), sin(pi * k / n)) for k in range(n)]
    cand = [mpc(0, 0)]
    for u in axes:
        for v in S:
            ct = (u.real * v.real + u.imag * v.imag)
            for c in old:
                disc = ct * ct - (1 - c)
                if disc < -TOL:
                    continue
                disc = max(disc, mpf(0))
                for t in (ct + sqrt(disc), ct - sqrt(disc)):
                    if fabs(t) > TOL:
                        cand.append(t * u)
    good = []
    def newvals(ds, known):
        out = []
        for d in ds:
            if not any(fabs(d - v) < TOL for v in known) and not any(fabs(d - v) < TOL for v in out):
                out.append(d)
        return out
    for q in cand:
        if any(abs(q - p) < TOL for p in S) or any(abs(q - g[0]) < TOL for g in good):
            continue
        nv = newvals([abs(q - p) ** 2 for p in S], old)
        if len(nv) <= budget:
            good.append((q, nv))
    best = []
    import itertools
    for r in range(1, len(good) + 1):
        hit = False
        for combo in itertools.combinations(range(len(good)), r):
            vals = []
            for i in combo:
                for v in good[i][1]:
                    if not any(fabs(v - w) < TOL for w in vals):
                        vals.append(v)
            for i, j in itertools.combinations(combo, 2):
                d = abs(good[i][0] - good[j][0]) ** 2
                if not any(fabs(d - w) < TOL for w in old) and not any(fabs(d - w) < TOL for w in vals):
                    vals.append(d)
            if len(vals) <= budget:
                best = combo
                hit = True
                break
        if not hit:
            break
    print(name, 'distances', len(old), 'budget', budget, 'candidates', len(good), 'largest set', n + len(best))


max_extension_numeric('R13', 13, 2)
max_extension_numeric('R15', 15, 1)
