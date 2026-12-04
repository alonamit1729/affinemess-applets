# The graphs Dot removes by cycle rigidity, run through my own search instead (circle rule only
# at fully ranked leaves), printing the leaves that survive the Gram tests.
import sys, json, time
sys.path.insert(0, '.')
import os
os.environ.setdefault('CIRCLES', 'leaf')
import endpoints as E
from thrackles import canon
import networkx as nx
cases = []
for m in (14, 15):
    surv = {tuple(map(tuple, g)) for g in json.load(open(f'survivors{m}.json'))}
    for g in json.load(open(f'graphs{m}.json')):
        if tuple(map(tuple, g)) not in surv:
            cases.append((m, g))
cases.append((13, [(i, (i + 6) % 13) for i in range(13)]))
for m, g in cases:
    t = time.time()
    H = nx.Graph(); H.add_edges_from(map(tuple, g))
    cyc = sorted(len(c) for c in nx.cycle_basis(H))
    st, cs, leaves = E.solve(m, g, node_limit=10 ** 6)
    print(m, 'cycles', cyc, dict(st), dict(cs), f'{time.time()-t:.0f}s', flush=True)
    P = E.Problem(m, g)
    for L in leaves[:4]:
        ranks = {P.pairs[i]: v for i, v in enumerate(L)}
        steps = {}
        for (i, j), v in ranks.items():
            k = min(j - i, m - (j - i)); steps.setdefault(k, set()).add(v)
        print('    leaf: ranks by cyclic step', {k: sorted(v) for k, v in sorted(steps.items())},
              ' circles', [sorted(c) for c in E.same_side(P, [frozenset([v]) for v in L])[1] if len(c) >= 8])
