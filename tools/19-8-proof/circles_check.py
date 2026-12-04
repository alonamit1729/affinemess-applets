# Largest sets with at most eight distances containing a regular 13-gon or a regular 15-gon (exact).
import sys, time
from itertools import combinations
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from partA import polygon, ft, fd

def max_ext(Y, b):
    old = Y.distances()
    good, irr = ft.candidates(Y, b)
    assert not irr
    cands = list(good.items())
    vals = {v for _, nv in cands for v in nv}
    # new values may also occur only between added points (fix, 20 Nov 2026; no effect on results)
    vals |= {Y.d2(a, b) for (a, _), (b, _) in combinations(cands, 2)} - old
    vals = sorted(vals, key=repr)
    best = []
    choices = [frozenset(c) for r in range(b + 1) for c in combinations(vals, r)]
    for V in choices:
        if len(V) < b and len(vals) >= b:   # a smaller value set is covered by a larger one
            continue
        pool = [y for y, nv in cands if nv <= V]
        allow = old | V
        n = len(pool); adj = [0] * n
        for i, j in combinations(range(n), 2):
            if Y.d2(pool[i], pool[j]) in allow: adj[i] |= 1 << j; adj[j] |= 1 << i
        cur = []
        def clique(P, R):
            nonlocal cur
            if not P:
                if len(R) > len(cur): cur = list(R)
                return
            while P:
                if len(R) + P.bit_count() <= len(cur): return
                low = P & -P; j = low.bit_length() - 1; P ^= low
                clique(P & adj[j], R + [j])
        clique((1 << n) - 1, [])
        if len(cur) > len(best): best = cur
    return len(cands), len(best)

for n in (13, 15):
    t = time.time()
    Y, K = polygon(n)
    b = 8 - len(Y.distances())
    print(f'R{n}: {len(Y.distances())} distances, budget {b}:', max_ext(Y, b), f'{time.time()-t:.0f}s')
