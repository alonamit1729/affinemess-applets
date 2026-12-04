"""Independent enumeration of possible diameter graphs on m endpoints in convex position.

Vertices 0..m-1 in cyclic order on the hull.  A diameter graph is a set of chords such that
any two of them share an endpoint or cross (Hopf-Pannwitz), every vertex lies on a chord (all
m points are diameter endpoints), and here: no vertex cover of size <= 6.  Listed up to
rotation and reflection.  No other property is assumed (not even "at most one cycle")."""
import sys, json, time
from itertools import combinations

def crosses(e, f, m):
    a, b = e; c, d = f
    if len({a, b, c, d}) < 4:
        return True
    inside = lambda x: a < x < b
    return inside(c) != inside(d)

def min_cover(edges, m):
    # exact vertex cover number by branching (small graphs)
    def tau(E):
        if not E:
            return 0
        u, v = E[0]
        return 1 + min(tau([e for e in E if u not in e]), tau([e for e in E if v not in e]))
    return tau(list(edges))

def canon(edges, m):
    best = None
    for r in range(m):
        for s in (1, -1):
            f = lambda x: (s * x + r) % m
            key = tuple(sorted(tuple(sorted((f(a), f(b)))) for a, b in edges))
            if best is None or key < best:
                best = key
    return best

def enumerate_graphs(m, need_cover=7):
    chords = list(combinations(range(m), 2))
    n = len(chords)
    ok = [0] * n
    for i, j in combinations(range(n), 2):
        if crosses(chords[i], chords[j], m):
            ok[i] |= 1 << j; ok[j] |= 1 << i
    full = (1 << m) - 1
    vmask = [(1 << a) | (1 << b) for a, b in chords]
    reach = [0] * n                       # vertices touched by chords j >= i compatible later
    found = set()
    count = 0
    # cliques built in increasing chord index; prune if some vertex can no longer be covered
    def rec(start, P, chosen, covered):
        nonlocal count
        if covered == full:
            count += 1
            E = [chords[c] for c in chosen]
            if min_cover(E, m) >= need_cover:
                found.add(canon(E, m))
        avail = covered
        Q = P
        while Q:
            low = Q & -Q; j = low.bit_length() - 1; Q ^= low
            avail |= vmask[j]
        if avail != full:
            return
        Q = P
        while Q:
            low = Q & -Q; j = low.bit_length() - 1; Q ^= low
            rec(j + 1, Q & ok[j], chosen + [j], covered | vmask[j])
    rec(0, (1 << n) - 1, [], 0)
    return count, found

if __name__ == '__main__':
    for m in map(int, sys.argv[1:]):
        t = time.time()
        count, found = enumerate_graphs(m)
        print(m, 'covering thrackle edge sets:', count, ' with cover >= 7, up to symmetry:', len(found),
              f'{time.time()-t:.0f}s', flush=True)
        json.dump(sorted([list(map(list, g)) for g in found]), open(f'graphs{m}.json', 'w'))
