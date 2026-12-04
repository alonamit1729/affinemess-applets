import sys, json, os
sys.path.insert(0, '.')
os.environ['CIRCLES'] = 'leaf'
import endpoints as E
m = int(sys.argv[1]); idx = json.loads(sys.argv[2])
if m == 13:
    graphs = {0: [(i, (i + 6) % 13) for i in range(13)]}
elif sys.argv[3:] == ['cycle15']:
    graphs = {0: [(i, (i + 7) % 15) for i in range(15)]}
else:
    G = json.load(open(f'survivors{m}.json')); graphs = {i: G[i] for i in idx}
for i in idx:
    st, cs, leaves = E.solve(m, graphs[i], node_limit=10 ** 7)
    P = E.Problem(m, graphs[i])
    sides = []
    for L, circ in E.solve.circle_leaves:
        side = sorted({L[P.p(k, (k + 1) % m)] for k in range(m)})
        steps = {s: sorted({L[P.p(k, (k + s) % m)] for k in range(m)}) for s in range(1, m // 2 + 1)}
        sides.append((side, steps, [len(c) for c in circ]))
    print(m, i, dict(st), 'circle leaves:', len(E.solve.circle_leaves), flush=True)
    for s in {json.dumps(x) for x in sides}:
        print('    side ranks / ranks by step / circle sizes:', s, flush=True)
