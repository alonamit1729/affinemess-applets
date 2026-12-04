# Part A: every set X with at most eight distances containing one of the 84 fourteen-point
# seven-distance sets Y.  Here: the largest such X, for each Y (exact arithmetic).
import sys, json, time
from fractions import Fraction
from itertools import combinations
import sympy as sp
import os
P167 = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '16-7-proof')  # tools/16-7-proof
sys.path.insert(0, P167)
sys.path.insert(0, os.path.join(P167, 'fourteen'))
import fewdist as fd
import fourteen as ft


def polygon(n, drop=(), centre=False):
    x = sp.Symbol('x')
    mp_ = sp.Poly(sp.minimal_polynomial(2 * sp.cos(2 * sp.pi / n), x), x)
    co = [Fraction(int(sp.Rational(c).p), int(sp.Rational(c).q)) for c in reversed(mp_.all_coeffs())]
    K = fd.NumberField(co)
    c = K.t
    root = K.real_roots - 1                     # 2cos(2pi/n) is the largest root
    a, b = K.one, K.one - K.one                 # zeta^0 = 1 + 0*zeta
    pts = []
    for k in range(n):
        if k not in drop:
            pts.append((a, b))
        a, b = -b, a + c * b
    if centre:
        pts.append((K.one - K.one, K.one - K.one))
    half = Fraction(1, 2)
    return fd.Configuration(pts, K.one, K.one, c * half, root), K


def max_extension(Y, b=1, limit=None):
    """Largest set of candidate points that can be added to Y with at most b new values."""
    old = Y.distances()
    good, irr = ft.candidates(Y, b)
    assert not irr
    cands = list(good.items())
    best = []
    values = {v for _, nv in cands for v in nv} | {None}
    # the new value may also occur only between two added points (fix, 20 Nov 2026; no effect on results)
    zero = [y for y, nv in cands if not nv]
    values |= {Y.d2(a, b) for a, b in combinations(zero, 2)} - old
    for v in values:                            # the single new value (or none)
        allow = old | ({v} if v is not None else set())
        pool = [y for y, nv in cands if nv <= {v} - {None}]
        n = len(pool)
        adj = [0] * n
        for i, j in combinations(range(n), 2):
            if Y.d2(pool[i], pool[j]) in allow:
                adj[i] |= 1 << j; adj[j] |= 1 << i
        cur = []
        def clique(P, R):
            nonlocal cur
            if not P:
                if len(R) > len(cur): cur = list(R)
                return
            while P:
                if len(R) + P.bit_count() <= len(cur): return
                low = P & -P; j = low.bit_length() - 1; P ^= low
                clique(P & adj[j], R + [pool[j]])
        clique((1 << n) - 1, [])
        if len(cur) > len(best): best = cur
    return len(cands), best


if __name__ == '__main__':
    res = json.load(open(os.path.join(P167, 'fourteen', 'result.json')))
    out = []
    t0 = time.time()
    for i, s in enumerate(res['sets']):
        F = lambda z: Fraction(z)
        Y = fd.Configuration([(F(x), F(y)) for x, y in s['points']], F(s['A']), F(s['B']), F(s['C']))
        assert len(Y.points) == 14 and len(Y.distances()) == 7
        nc, best = max_extension(Y)
        out.append({'set': i, 'candidates': nc, 'max_added': len(best)})
        print(i, nc, len(best), f'{time.time()-t0:.0f}s', flush=True)
    for name, (n, drop, centre) in {'R14': (14, (), False), 'R15-v': (15, (0,), False),
                                    'R13+c': (13, (), True)}.items():
        Y, K = polygon(n, drop, centre)
        assert len(Y.points) == 14 and len(Y.distances()) == 7, len(Y.distances())
        nc, best = max_extension(Y)
        out.append({'set': name, 'candidates': nc, 'max_added': len(best)})
        print(name, nc, len(best), f'{time.time()-t0:.0f}s', flush=True)
    json.dump(out, open('partA.json', 'w'), indent=0)
