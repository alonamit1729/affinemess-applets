# Numerical exploration: solve angle sum + closure for every word, count distinct distances.
import numpy as np, json, sys, time
from scipy.optimize import least_squares
words = json.load(open('words13.json'))
PI = np.pi

def points(g):
    v = np.empty(13, complex); v[0] = 1
    for t in range(1, 13):
        v[t] = -np.exp(1j * g[t]) * v[t - 1]
    P = np.zeros(13, complex); pos = 0j
    for t in range(13):
        P[(7 * t) % 13] = pos; pos += v[t]
    return P, pos

def closure(g):
    return points(g)[1]

def ndist(P, tol=1e-7):
    d = np.sort(np.abs(P[:, None] - P[None, :])[np.triu_indices(13, 1)])
    return 1 + int(np.sum(np.diff(d) > tol))

def solve_word(w, starts=60, rng=np.random.default_rng(0)):
    w = np.array(w); L = sorted(set(w.tolist())); k = len(L)
    cnt = [int((w == l).sum()) for l in L]
    sols = []
    def gvec(x):
        vals = list(x) + [(PI - sum(c * v for c, v in zip(cnt[:-1], x))) / cnt[-1]]
        return np.array([vals[L.index(l)] for l in w]), vals
    def res(x):
        g, vals = gvec(x); z = closure(g)
        return [z.real, z.imag]
    for _ in range(starts):
        x0 = rng.uniform(0.02, PI / 3 - 0.02, size=k - 1)
        r = least_squares(res, x0, xtol=1e-15, ftol=1e-15, gtol=1e-15)
        g, vals = gvec(r.x)
        if np.hypot(*res(r.x)) < 1e-11 and all(0 < v < PI / 3 for v in vals):
            if max(vals) - min(vals) < 1e-7:
                continue                                    # the regular 13-gon
            if not any(np.allclose(vals, s, atol=1e-8) for s, _ in sols):
                P, _ = points(g)
                sols.append((vals, ndist(P)))
    return sols

if __name__ == '__main__':
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    out = open(f'explore_{lo}_{hi}.jsonl', 'w')
    t0 = time.time()
    for i in range(lo, min(hi, len(words))):
        w = words[i]
        if len(set(w)) == 1: continue
        sols = solve_word(w, starts=40 if len(set(w)) == 3 else 30)
        out.write(json.dumps({'i': i, 'w': w, 'sols': [[list(map(float, v)), n] for v, n in sols]}) + '\n')
        if i % 500 == 0: print(i, f'{time.time()-t0:.0f}s', flush=True)
