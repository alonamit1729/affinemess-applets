"""Independent check (Claude, 20 Nov 2026), separate from g8-dot-check and fourteen.py.

(1) All 14-point subsets of the Eisenstein lattice Z[w] (w = e^{i pi/3}) whose squared distances lie in
    P = {1,3,4,7,9,12,13}, up to translation, rotation and reflection.  Expected: 81.
(2) For each of them, the largest planar set with at most eight distances containing it.

Step (2) uses the propagation lemma: a noncollinear set S in Q(sqrt-3) with n points, q distances and at
most m points on a line, contained in X with at most k distances, forces X into Q(sqrt-3) when
n > m + 2(k - q).  Here n = 14, q = 7, k = 8 and m <= 7, so every added point p lies in Q(sqrt-3).
Candidates for p (Lemma: n - 1 = 13 > 2b with b = 1):
  (a) p has old (integer) squared distances to at least 12 anchors; then Tr(p * conj(a - a')) is an
      integer for all such anchors a, a', so p lies in the dual (for the trace form) of the lattice
      spanned by their differences.  We compute that dual for every 12-subset and search it.
  (b) a new value is taken by >= 3 anchors: p is the circumcentre of three anchors.
Points are pairs (x, y) meaning x + y w; N(x, y) = x^2 + x y + y^2.  Exact rational arithmetic.
"""
import json, sys, itertools, time
from fractions import Fraction as Fr
from math import gcd

P = {1, 3, 4, 7, 9, 12, 13}


def N(p):
    x, y = p
    return x * x + x * y + y * y


def sub(p, q):
    return (p[0] - q[0], p[1] - q[1])


SYM = []  # the 12 linear symmetries of Z[w] in (x, y) coordinates
rot = lambda p: (-p[1], p[0] + p[1])           # multiplication by w: w*(x + y w) = -y + (x + y) w
ref = lambda p: (p[0] + p[1], -p[1])           # complex conjugation: conj(w) = 1 - w
def _syms():
    out = []
    for r in range(6):
        for f in (False, True):
            def g(p, r=r, f=f):
                if f:
                    p = ref(p)
                for _ in range(r):
                    p = rot(p)
                return p
            out.append(g)
    return out
SYM = _syms()


def canon(S):
    best = None
    for g in SYM:
        T = [g(p) for p in S]
        for t in T:
            U = tuple(sorted(sub(u, t) for u in T))
            if best is None or U < best:
                best = U
    return best


def lattice_sets(n=14):
    V = [(x, y) for x in range(-5, 6) for y in range(-5, 6) if 0 < N((x, y)) <= 13 and N((x, y)) in P]
    idx = {v: i for i, v in enumerate(V)}
    adj = [0] * len(V)
    for i, j in itertools.combinations(range(len(V)), 2):
        if N(sub(V[i], V[j])) in P:
            adj[i] |= 1 << j
            adj[j] |= 1 << i
    found = set()
    # enumerate cliques of size n-1 in V; with the origin they form n-point sets
    def rec(R, Pm, last):
        if len(R) == n - 1:
            found.add(canon([(0, 0)] + [V[i] for i in R]))
            return
        if len(R) + Pm.bit_count() < n - 1:
            return
        while Pm:
            if len(R) + Pm.bit_count() < n - 1:
                return
            low = Pm & -Pm
            j = low.bit_length() - 1
            Pm ^= low
            rec(R + [j], Pm & adj[j], j)
    rec([], (1 << len(V)) - 1, -1)
    return sorted(found)


def collinear(p, q, r):
    return (q[0] - p[0]) * (r[1] - p[1]) == (q[1] - p[1]) * (r[0] - p[0])


def max_on_line(S):
    best = 2
    for p, q in itertools.combinations(S, 2):
        best = max(best, sum(1 for r in S if collinear(p, q, r)))
    return best


def dual_denominator(points):
    """Smallest D such that the trace-dual of the lattice L spanned by the differences of `points`
    is contained in (1/D) Z[w] ... we return the index [Z[w] : L]; the dual of L is contained in
    (1/(3*index)) Z[w] (the dual of Z[w] is (1/sqrt-3) Z[w], contained in (1/3) Z[w])."""
    vs = [sub(p, points[0]) for p in points[1:]]
    # Hermite normal form of the integer lattice spanned by vs (2-dim): index = |gcd of 2x2 minors|
    g = 0
    for u, v in itertools.combinations(vs, 2):
        g = gcd(g, int(abs(u[0] * v[1] - u[1] * v[0])))
    return g  # 0 if the points are collinear


def circumcentre(a, b, c):
    """Circumcentre of three non-collinear points in (x, y) coordinates for the form N.
    Solve 2<p, b - a> = N(b) - N(a), 2<p, c - a> = N(c) - N(a), <u, v> = u0 v0 + (u0 v1 + u1 v0)/2 + u1 v1."""
    def row(u):
        return (Fr(2 * u[0]) + u[1], Fr(u[0]) + 2 * u[1])  # 2<p,u> = p0 (2u0 + u1) + p1 (u0 + 2u1)
    r1, r2 = row(sub(b, a)), row(sub(c, a))
    s1, s2 = Fr(N(b) - N(a)), Fr(N(c) - N(a))
    det = r1[0] * r2[1] - r1[1] * r2[0]
    if det == 0:
        return None
    return ((s1 * r2[1] - s2 * r1[1]) / det, (r1[0] * s2 - r2[0] * s1) / det)


def candidates(S):
    S = [(Fr(x), Fr(y)) for x, y in S]
    old = {N(sub(p, q)) for p, q in itertools.combinations(S, 2)}
    assert old == {Fr(v) for v in P}
    m = max_on_line(S)
    assert 14 > m + 2 * (8 - 7), m
    # (a) dual-lattice search
    D = 1
    for T in itertools.combinations(S, 12):
        g = dual_denominator(list(T))
        assert g > 0
        D = D * g // gcd(D, g)
    den = 3 * D
    xs = [p[0] for p in S]
    ys = [p[1] for p in S]
    R = 5  # every candidate is within squared distance 13 of some anchor: |dx|,|dy| <= 4.17 in these coordinates
    cands = {}
    lo_x, hi_x = int(min(xs)) - R, int(max(xs)) + R
    lo_y, hi_y = int(min(ys)) - R, int(max(ys)) + R
    Sset = set(S)
    for X in range(lo_x * den, hi_x * den + 1):
        for Y in range(lo_y * den, hi_y * den + 1):
            p = (Fr(X, den), Fr(Y, den))
            if p in Sset:
                continue
            ds = [N(sub(p, a)) for a in S]
            if sum(1 for d in ds if d in old) < 12:
                continue
            new = {d for d in ds if d not in old}
            if len(new) <= 1:
                cands[p] = frozenset(new)
    # (b) circumcentres
    for a, b, c in itertools.combinations(S, 3):
        p = circumcentre(a, b, c)
        if p is None or p in Sset:
            continue
        ds = [N(sub(p, x)) for x in S]
        new = {d for d in ds if d not in old}
        if len(new) <= 1:
            cands[p] = frozenset(new)
    return S, old, m, den, cands


def extension(S):
    S, old, m, den, cands = candidates(S)
    # largest compatible set: one new value nu (or none) shared by all
    best = []
    values = {v for nv in cands.values() for v in nv} | {None}
    # the new value may also occur only between two added points
    zero = [p for p, nv in cands.items() if not nv]
    values |= {N(sub(a, b)) for a, b in itertools.combinations(zero, 2)} - old
    for nu in values:
        allow = old | ({nu} if nu is not None else set())
        pool = [p for p, nv in cands.items() if nv <= ({nu} - {None})]
        n = len(pool)
        adj = [0] * n
        for i, j in itertools.combinations(range(n), 2):
            if N(sub(pool[i], pool[j])) in allow:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
        cur = []
        def clique(Pm, Rl):
            nonlocal cur
            if not Pm:
                if len(Rl) > len(cur):
                    cur = list(Rl)
                return
            while Pm:
                if len(Rl) + Pm.bit_count() <= len(cur):
                    return
                low = Pm & -Pm
                j = low.bit_length() - 1
                Pm ^= low
                clique(Pm & adj[j], Rl + [pool[j]])
        clique((1 << n) - 1, [])
        if len(cur) > len(best):
            best = cur
    return len(cands), m, den, best


if __name__ == '__main__':
    t0 = time.time()
    sets = lattice_sets()
    print('lattice 14-point sets with squared distances in P:', len(sets), f'{time.time()-t0:.1f}s', flush=True)
    out = []
    for i, S in enumerate(sets):
        nc, m, den, best = extension(S)
        X = [tuple(map(str, p)) for p in best]
        out.append({'set': [list(p) for p in S], 'max_on_line': m, 'denominator': den,
                    'candidates': nc, 'max_added': len(best), 'added': X})
        print(i, 'line', m, 'den', den, 'cands', nc, 'max size', 14 + len(best), f'{time.time()-t0:.0f}s', flush=True)
    json.dump(out, open('lattice14_ext.json', 'w'), indent=0)
    from collections import Counter
    print('sizes:', Counter(14 + o['max_added'] for o in out))
