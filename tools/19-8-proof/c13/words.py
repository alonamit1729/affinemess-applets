# Cyclic words of length 13 over at most three letters, up to rotation, reflection and renaming.
import numpy as np, json, time
t0 = time.time()
N = 13
codes = np.arange(3 ** N, dtype=np.int64)
W = np.stack([(codes // 3 ** k) % 3 for k in range(N)], axis=1).astype(np.int8)  # W[:, t]
pw = (3 ** np.arange(N)).astype(np.int64)
best = np.full(len(codes), np.iinfo(np.int64).max)
perms = [(0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)]
for r in range(N):
    for s in (1, -1):
        idx = [(s * t + r) % N for t in range(N)]
        V = W[:, idx]
        for p in perms:
            code = (np.array(p, dtype=np.int64)[V] * pw).sum(axis=1)
            np.minimum(best, code, out=best)
reps = np.unique(best)
words = [[int(x) for x in (r // pw) % 3] for r in reps]
by = {}
for w in words:
    by.setdefault(len(set(w)), []).append(w)
print({k: len(v) for k, v in by.items()}, f'{time.time()-t0:.0f}s')
json.dump(words, open('words13.json', 'w'))
