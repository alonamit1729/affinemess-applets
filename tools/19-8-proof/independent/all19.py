"""All sets with <= 8 distances and 19 points containing one of the 81 lattice 14-point sets
(Remark rem:19 of the paper): every compatible set of 5 candidates; test similarity to H_2."""
import json, itertools
from fractions import Fraction as Fr
import lattice14 as L

H2 = [(a, b) for a in range(-2, 3) for b in range(-2, 3) if abs(a + b) <= 2]
assert len(H2) == 19
cH2 = L.canon(H2)
res = json.load(open('lattice14_ext.json'))
n19 = nonint = nonH = 0
for o in res:
    S = [(int(a), int(b)) for a, b in o['set']]
    S, old, m, den, cands = L.candidates(S)
    items = list(cands.items())
    for combo in itertools.combinations(range(len(items)), 5):
        nv = set().union(*(items[i][1] for i in combo))
        pts = [items[i][0] for i in combo]
        for p, q in itertools.combinations(pts, 2):
            d = L.N(L.sub(p, q))
            if d not in old:
                nv.add(d)
        if len(nv) > 1:
            continue
        n19 += 1
        X = S + pts
        if any(c.denominator != 1 for p in X for c in p):
            nonint += 1
            continue
        if L.canon([(int(a), int(b)) for a, b in X]) != cH2:
            nonH += 1
print('19-point extensions (core fixed):', n19, 'non-integral:', nonint, 'integral but not H_2:', nonH)
