# The 13-cycle: same rules as endpoints.solve (circle rule only at fully ranked leaves), split
# into subproblems after a few branchings and run on a process pool, with progress output.
import sys, json, time, os
os.environ['CIRCLES'] = 'leaf'
sys.path.insert(0, '.')
import endpoints as E
from collections import Counter
from multiprocessing import Pool

m = 13
G = [(i, (i + 6) % 13) for i in range(13)]
P = E.Problem(m, G)

from itertools import combinations
QUADS = [tuple(P.p(i, j) for i, j in combinations(Q, 2)) for Q in combinations(range(m), 4)]


def n_full(dom):
    return sum(all(len(dom[i]) == 1 for i in q) for q in QUADS)


def expand(dom, changed, parent_full=-1):
    """One node: returns ('dead', reason) or ('leaf', info) or ('split', children).  The Gram
    test is skipped when no quadruple became fully ranked since the parent (which passed it
    with the same equations)."""
    if not E.propagate(P, dom, changed):
        return 'dead', 'bisector'
    verdict, circles = E.same_side(P, dom)
    if verdict == 'contradiction':
        return 'dead', 'same-side'
    full = n_full(dom)
    if full != parent_full and E.gram_test(P, dom):
        return 'dead', 'gram'
    open_ = [i for i, d in enumerate(dom) if len(d) > 1]
    if not open_:
        if E.gram_test(P, dom, lift=True):
            return 'dead', 'gram-lift'
        big = [sorted(c) for c in circles if len(c) >= 8]
        L = [sorted(d)[0] for d in dom]
        steps = {s: sorted({L[P.p(k, (k + s) % m)] for k in range(m)}) for s in range(1, 7)}
        return 'leaf', {'circles': big, 'steps': steps}
    i = min(open_, key=lambda j: (len(dom[j]), j))
    kids = []
    for v in sorted(dom[i]):
        d2 = list(dom); d2[i] = frozenset([v]); kids.append((d2, [i], full))
    return 'split', kids

def run(task):
    idx, dom, changed, pf = task
    stats, leaves = Counter(), []
    stack = [(dom, changed, pf)]
    while stack:
        d, c, pf = stack.pop()
        stats['nodes'] += 1
        kind, x = expand(d, c, pf)
        if kind == 'dead': stats[x] += 1
        elif kind == 'leaf':
            stats['leaf'] += 1
            if len(leaves) < 20: leaves.append(x)
        else: stack.extend(x)
    return idx, dict(stats), leaves

if __name__ == '__main__':
    t0 = time.time()
    frontier = [(list(P.dom0), None, -1)]
    stats = Counter()
    while len(frontier) < 400:
        nxt = []
        for d, c, *pf in frontier:
            kind, x = expand(d, c, *(pf or [-1]))
            stats['nodes'] += 1
            if kind == 'dead': stats[x] += 1
            elif kind == 'leaf': stats['leaf'] += 1; print('leaf', x, flush=True)
            else: nxt.extend(x)
        if not nxt: break
        frontier = nxt
    print('frontier', len(frontier), dict(stats), f'{time.time()-t0:.0f}s', flush=True)
    seen = set()
    path = 'c13_done.jsonl'
    done = {}
    if os.path.exists(path):
        for l in open(path):
            r = json.loads(l); done[r['idx']] = r
    for r in done.values():
        stats.update(r['stats'])
    tasks = [(k, d, c, pf) for k, (d, c, pf) in enumerate(frontier) if k not in done]
    print('resuming:', len(done), 'done,', len(tasks), 'to go', flush=True)
    with Pool(2) as pool, open(path, 'a') as fh:
        for n_, (idx, st, lv) in enumerate(pool.imap_unordered(run, tasks)):
            fh.write(json.dumps({'idx': idx, 'stats': st, 'leaves': lv}) + '\n'); fh.flush()
            stats.update(st)
            for x in lv:
                key = json.dumps(x, sort_keys=True)
                if key not in seen:
                    seen.add(key); print('leaf', key, flush=True)
            print(len(done) + n_ + 1, '/', len(frontier), dict(stats), f'{time.time()-t0:.0f}s', flush=True)
    print('DONE', dict(stats), f'{time.time()-t0:.0f}s', flush=True)
