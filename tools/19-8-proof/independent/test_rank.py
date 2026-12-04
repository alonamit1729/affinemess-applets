import json, math, cmath, itertools, time
import ranksearch as RS
# sanity 1: regular polygons' true ranks are not excluded (they must end as circle leaves)
def true_ranks(pts):
    ds = sorted({round(abs(p - q), 9) for p, q in itertools.combinations(pts, 2)})
    return ds
for n in (14, 15):
    pts = [cmath.exp(2j * math.pi * k / n) for k in range(n)]
    ds = sorted({round(abs(p - q), 9) for p, q in itertools.combinations(pts, 2)})
    # embed into 8 ranks: the n//2 chord lengths get ranks shifted so the largest is 8
    shift = 8 - len(ds)
    G = RS.Graph(n, [(i, (i + n // 2) % n) for i in range(n)] if n == 14 else [(i, (i + 7) % n) for i in range(n)])
    for sh in range(0, shift + 1):
        dom = []
        for (i, j) in G.pairs:
            r = ds.index(round(abs(pts[i] - pts[j]), 9)) + 1
            r = 8 if r == len(ds) else r + sh
            dom.append(1 << r)
        ok = RS.propagate(G, dom, range(len(G.pairs)))
        g = RS.planarity_test(G, dom, True) if ok else None
        print('R%d shift %d: propagation ok %s, planarity contradiction %s, largest circle %d' % (n, sh, ok, g, RS.circles(G, dom)))
# sanity 2: H_2 quadruples
H2 = [complex(a + b / 2, b * math.sqrt(3) / 2) for a in range(-2, 3) for b in range(-2, 3) if abs(a + b) <= 2]
vals = sorted({round(abs(p - q) ** 2, 9) for p, q in itertools.combinations(H2, 2)})
bad = 0
for quad in itertools.combinations(range(19), 4):
    rk = tuple(vals.index(round(abs(H2[a] - H2[b]) ** 2, 9)) + 1 for a, b in itertools.combinations(quad, 2))
    g = RS.planarity_poly(rk)
    if g is None:
        bad += 1
    elif g:
        # evaluate at the true gaps
        gaps = [vals[0]] + [vals[i] - vals[i - 1] for i in range(1, 8)]
        v = sum(c * math.prod(gaps[k] ** e for k, e in enumerate(mo)) for mo, c in g[0])
        if abs(v) > 1e-6:
            bad += 1
print('H2 quadruples checked: 3876, failures', bad)
