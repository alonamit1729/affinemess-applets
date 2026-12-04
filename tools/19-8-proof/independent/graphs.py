"""Independent enumeration (Claude, 20 Nov 2026; written without looking at thrackles.py) of the
possible diameter graphs on m points in convex position: sets of chords of a convex m-gon that pairwise
meet (share an endpoint or cross), cover every vertex, and have no vertex cover with at most 6 vertices.
Counted up to rotation and reflection.  Expected (thrackles.py): none for m <= 12, 1 for m = 13,
106 for m = 14, 783 for m = 15.
"""
import sys, json, itertools


def meets(e, f, m):
    a, b = e
    c, d = f
    if len({a, b, c, d}) < 4:
        return True
    inside = lambda x: a < x < b
    return inside(c) != inside(d)


def min_cover(m, edges):
    adj = [0] * m
    for a, b in edges:
        adj[a] |= 1 << b
        adj[b] |= 1 << a
    best = [m]
    def rec(alive_edges_mask_vertices, size):
        # alive: bitmask of vertices still present; branch on a vertex of max degree
        if size >= best[0]:
            return
        alive = alive_edges_mask_vertices
        v, dv = -1, 0
        x = alive
        while x:
            low = x & -x
            u = low.bit_length() - 1
            x ^= low
            du = (adj[u] & alive).bit_count()
            if du > dv:
                v, dv = u, du
        if dv == 0:
            best[0] = size
            return
        # either v is in the cover, or all its neighbours are
        rec(alive & ~(1 << v), size + 1)
        nb = adj[v] & alive
        rec(alive & ~nb & ~(1 << v), size + nb.bit_count())
    rec((1 << m) - 1, 0)
    return best[0]


def canon(m, edges):
    best = None
    for r in range(m):
        for s in (1, -1):
            f = lambda x: (s * x + r) % m
            E = tuple(sorted(tuple(sorted((f(a), f(b)))) for a, b in edges))
            if best is None or E < best:
                best = E
    return best


def enumerate_graphs(m, cover_min=7):
    chords = [(a, b) for a in range(m) for b in range(a + 1, m)]
    found = set()
    total = [0]
    chosen = []
    covered = [0] * m

    def rec(i):
        # all chords with smaller endpoint < chords[i][0] have been decided
        if i == len(chords):
            if all(covered):
                total[0] += 1
                if min_cover(m, chosen) >= cover_min:
                    found.add(canon(m, chosen))
            return
        a, b = chords[i]
        # prune: vertex a-1 is finished when we move past the group with smaller endpoint a-1
        if i > 0 and chords[i - 1][0] != a:
            if not covered[chords[i - 1][0]]:
                return
        e = chords[i]
        if all(meets(e, f, m) for f in chosen):
            chosen.append(e)
            covered[a] += 1
            covered[b] += 1
            rec(i + 1)
            chosen.pop()
            covered[a] -= 1
            covered[b] -= 1
        rec(i + 1)

    rec(0)
    return total[0], sorted(found)


if __name__ == '__main__':
    res = {}
    for m in map(int, sys.argv[1:]):
        tot, gs = enumerate_graphs(m)
        res[m] = gs
        print(m, 'covering edge sets', tot, 'with cover >= 7 up to symmetry', len(gs), flush=True)
    json.dump({m: [list(map(list, g)) for g in gs] for m, gs in res.items()}, open('graphs_indep.json', 'w'))
