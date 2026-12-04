"""Independent implementation (Claude, 20 Nov 2026) of the rank search of Section 6 of the paper
"Planar eight-distance sets have at most nineteen points", written from the paper's description of the
rules, not from endpoints.py.

Endpoints p_0..p_{m-1} in convex position, cyclic order; every pair gets a rank 1..8, 8 exactly on the
diameter graph.  Squared distances d_r^2 = x_1 + ... + x_r, gaps x_i > 0.

(B) for a pair {a, b} and each of the two boundary arcs from p_a to p_b, the signs of r(x,a) - r(x,b)
    along the arc read  -...- (0) +...+  (at most one 0).
(S) for c, d strictly inside one arc between p_j and p_k: not (r(j,c) = r(j,d) and r(k,c) = r(k,d)).
    Propagated: if three of the four ranks are fixed and r(j,c) = r(j,d), then r(k,d) != r(k,c), etc.
    If r(j,c) = r(k,d) and r(k,c) = r(j,d), then j, k, c, d are concyclic (recorded at leaves).
(G) Gram determinant of a fully ranked quadruple vanishes; one-signed factors are dropped; a one-signed
    nonzero linear combination is a contradiction (rows of the reduced echelon form; at leaves also with
    every equation multiplied by every gap).

Output per graph: nodes, closures by rule, leaves, circle leaves with the size of their largest circle,
and any surviving leaf (none expected).
"""
import sys, json, time
from itertools import combinations
from functools import lru_cache
from collections import Counter
import flint

R = 8
FULL = sum(1 << r for r in range(1, 8))      # ranks 1..7


def popcount(x):
    return bin(x).count('1')


def lowest(x):
    return (x & -x).bit_length() - 1


class Graph:
    def __init__(self, m, edges):
        self.m = m
        self.pairs = [(i, j) for i in range(m) for j in range(i + 1, m)]
        self.idx = {}
        for k, (i, j) in enumerate(self.pairs):
            self.idx[(i, j)] = self.idx[(j, i)] = k
        E = {(min(a, b), max(a, b)) for a, b in edges}
        self.dom0 = [(1 << 8) if p in E else FULL for p in self.pairs]
        # arc constraints: (a, b, [x1, x2, ...]) listing the arc from a to b
        self.arcs = []
        for a, b in self.pairs:
            fwd = [(a + s) % m for s in range(1, (b - a) % m)]
            bwd = [(a - s) % m for s in range(1, (a - b) % m)]
            for arc in (fwd, bwd):
                if arc:
                    self.arcs.append((a, b, [(self.idx[(x, a)], self.idx[(x, b)]) for x in arc]))
        self.arcs_of = [[] for _ in self.pairs]
        for k, (a, b, arc) in enumerate(self.arcs):
            for pa, pb in arc:
                self.arcs_of[pa].append(k)
                self.arcs_of[pb].append(k)
        # same-side quadruples: (jc, kc, jd, kd, (j,k,c,d))
        self.ss = []
        for j, k in self.pairs:
            for arc in ([(j + s) % m for s in range(1, (k - j) % m)], [(j - s) % m for s in range(1, (j - k) % m)]):
                for c, d in combinations(arc, 2):
                    self.ss.append((self.idx[(j, c)], self.idx[(k, c)], self.idx[(j, d)], self.idx[(k, d)], (j, k, c, d)))
        self.ss_of = [[] for _ in self.pairs]
        for t, q in enumerate(self.ss):
            for p in q[:4]:
                self.ss_of[p].append(t)
        self.quads = list(combinations(range(m), 4))
        self.quad_pairs = [tuple(self.idx[(u, v)] for u, v in combinations(q, 2)) for q in self.quads]


# ---- (B) ----
NEG, ZER, POS = 1, 2, 4


def sign_set(A, B):
    s = 0
    if lowest(A) < B.bit_length() - 1:
        s |= NEG
    if A & B:
        s |= ZER
    if A.bit_length() - 1 > lowest(B):
        s |= POS
    return s


def feasible_signs(S):
    """S: list of sign sets.  Allowed words: NEG* ZER? POS*.  Returns per-position feasible signs, or None."""
    n = len(S)
    # forward states: 1 = still negative phase (only NEG so far), 2 = after the zero, 4 = positive phase
    f = [0] * (n + 1)
    f[0] = 1
    for i in range(n):
        st = 0
        if f[i] & 1 and S[i] & NEG:
            st |= 1
        if f[i] & 1 and S[i] & ZER:
            st |= 2
        if f[i] and S[i] & POS:
            st |= 4
        f[i + 1] = st
    if not f[n]:
        return None
    # backward: states from which the rest can be completed
    g = [0] * (n + 1)
    g[n] = 7
    for i in range(n - 1, -1, -1):
        st = 0
        if S[i] & NEG and g[i + 1] & 1:
            st |= 1
        if S[i] & ZER and g[i + 1] & 2:
            st |= 1
        if S[i] & POS and g[i + 1] & 4:
            st |= 7
        g[i] = st
    out = []
    for i in range(n):
        s = 0
        if f[i] & 1 and S[i] & NEG and g[i + 1] & 1:
            s |= NEG
        if f[i] & 1 and S[i] & ZER and g[i + 1] & 2:
            s |= ZER
        if f[i] and S[i] & POS and g[i + 1] & 4:
            s |= POS
        if not s:
            return None
        out.append(s)
    return out


def prune(A, B, signs):
    A2 = 0
    for u in range(1, 9):
        if A >> u & 1:
            for v in range(1, 9):
                if B >> v & 1:
                    s = NEG if u < v else ZER if u == v else POS
                    if s & signs:
                        A2 |= 1 << u
                        break
    B2 = 0
    for v in range(1, 9):
        if B >> v & 1:
            for u in range(1, 9):
                if A2 >> u & 1:
                    s = NEG if u < v else ZER if u == v else POS
                    if s & signs:
                        B2 |= 1 << v
                        break
    return A2, B2


def single(x):
    return x and not (x & (x - 1))


def val(x):
    return x.bit_length() - 1


def propagate(G, dom, todo_pairs):
    arcs = set()
    sss = set()
    for p in todo_pairs:
        arcs.update(G.arcs_of[p])
        sss.update(G.ss_of[p])
    while arcs or sss:
        while arcs:
            k = arcs.pop()
            a, b, arc = G.arcs[k]
            S = [sign_set(dom[pa], dom[pb]) for pa, pb in arc]
            if any(s == 0 for s in S):
                return False
            F = feasible_signs(S)
            if F is None:
                return False
            for (pa, pb), f in zip(arc, F):
                A2, B2 = prune(dom[pa], dom[pb], f)
                if not A2 or not B2:
                    return False
                for p, new in ((pa, A2), (pb, B2)):
                    if new != dom[p]:
                        dom[p] = new
                        arcs.update(G.arcs_of[p])
                        sss.update(G.ss_of[p])
        while sss:
            t = sss.pop()
            jc, kc, jd, kd, _ = G.ss[t]
            # forbidden: r(jc) = r(jd) and r(kc) = r(kd)
            for (u, v), (w, z) in (((jc, jd), (kc, kd)), ((kc, kd), (jc, jd))):
                if single(dom[u]) and single(dom[v]) and dom[u] == dom[v]:
                    if single(dom[w]) and single(dom[z]) and dom[w] == dom[z]:
                        return False
                    if single(dom[w]) and dom[z] & dom[w]:
                        dom[z] &= ~dom[w]
                        if not dom[z]:
                            return False
                        arcs.update(G.arcs_of[z]); sss.update(G.ss_of[z])
                    elif single(dom[z]) and dom[w] & dom[z]:
                        dom[w] &= ~dom[z]
                        if not dom[w]:
                            return False
                        arcs.update(G.arcs_of[w]); sss.update(G.ss_of[w])
    return True


# ---- (G) ----
CTX = flint.fmpz_mpoly_ctx.get(('y', R), 'deglex')
Y = CTX.gens()
SQ = [None]
acc = CTX.from_dict({})
for r in range(R):
    acc = acc + Y[r]
    SQ.append(acc)


@lru_cache(maxsize=None)
def planarity_poly(ranks):
    """ranks of (01, 02, 03, 12, 13, 23) for points 0..3.  Returns None if the determinant has no
    factor that can vanish for positive gaps; () if it vanishes identically; else (key,) with the
    product of the factors that can vanish, as a sorted tuple of (monomial, coefficient)."""
    s01, s02, s03, s12, s13, s23 = (SQ[r] for r in ranks)
    # Gram matrix of p1-p0, p2-p0, p3-p0 (times 2)
    a11, a22, a33 = 2 * s01, 2 * s02, 2 * s03
    a12 = s01 + s02 - s12
    a13 = s01 + s03 - s13
    a23 = s02 + s03 - s23
    det = a11 * (a22 * a33 - a23 * a23) - a12 * (a12 * a33 - a13 * a23) + a13 * (a12 * a23 - a13 * a22)
    if det == 0:
        return ()
    _, facs = det.factor()
    keep = CTX.from_dict({(0,) * R: 1})
    any_kept = False
    for f, e in facs:
        cs = [int(c) for c in f.to_dict().values()]
        if all(c > 0 for c in cs) or all(c < 0 for c in cs):
            continue
        keep = keep * f
        any_kept = True
    if not any_kept:
        return None
    return (tuple(sorted((tuple(int(x) for x in mono), int(c)) for mono, c in keep.to_dict().items())),)


def contradiction(polys):
    monos = sorted({mono for p in polys for mono, _ in p})
    col = {mo: i for i, mo in enumerate(monos)}
    rows = []
    for p in polys:
        row = [0] * len(monos)
        for mo, c in p:
            row[col[mo]] = c
        nz = [v for v in row if v]
        if all(v > 0 for v in nz) or all(v < 0 for v in nz):
            return True
        rows.append(row)
    M = flint.fmpq_mat(len(rows), len(monos), [v for row in rows for v in row])
    E, rk = M.rref()
    for i in range(rk):
        nz = [E[i, j] for j in range(len(monos)) if E[i, j] != 0]
        if nz and (all(v > 0 for v in nz) or all(v < 0 for v in nz)):
            return True
    return False


def planarity_test(G, dom, lift):
    polys = set()
    for qp in G.quad_pairs:
        if all(single(dom[p]) for p in qp):
            g = planarity_poly(tuple(val(dom[p]) for p in qp))
            if g is None:
                return True
            if g:
                polys.add(g[0])
    if not polys:
        return False
    if lift:
        L = set()
        for p in polys:
            for i in range(R):
                L.add(tuple(sorted((tuple(e + (1 if k == i else 0) for k, e in enumerate(mo)), c) for mo, c in p)))
        polys = L
    return contradiction(list(polys))


def circles(G, dom):
    cs = []
    for jc, kc, jd, kd, quad in G.ss:
        if val(dom[jc]) == val(dom[kd]) and val(dom[kc]) == val(dom[jd]):
            cs.append(set(quad))
    merged = []
    for S in cs:
        S = set(S)
        changed = True
        while changed:
            changed = False
            for T in merged:
                if len(S & T) >= 3:
                    S |= T
                    merged.remove(T)
                    changed = True
                    break
        merged.append(S)
    return max((len(c) for c in merged), default=0)


def search(m, edges, node_limit=5 * 10 ** 6):
    G = Graph(m, edges)
    st = Counter()
    circle_sizes = Counter()
    survivors = []

    def node(dom, changed):
        st['nodes'] += 1
        if st['nodes'] > node_limit:
            raise RuntimeError('node limit')
        if not propagate(G, dom, changed):
            st['B/S'] += 1
            return
        if planarity_test(G, dom, False):
            st['G'] += 1
            return
        open_ = [p for p in range(len(dom)) if not single(dom[p])]
        if not open_:
            if planarity_test(G, dom, True):
                st['G4'] += 1
                return
            c = circles(G, dom)
            if c >= 8:
                st['circle leaf'] += 1
                circle_sizes[c] += 1
                return
            st['SURVIVOR'] += 1
            survivors.append([val(d) for d in dom])
            return
        p = min(open_, key=lambda q: (popcount(dom[q]), -q))
        x = dom[p]
        while x:
            low = x & -x
            x ^= low
            d2 = list(dom)
            d2[p] = low
            node(d2, [p])

    node(list(G.dom0), range(len(G.pairs)))
    return st, circle_sizes, survivors


if __name__ == '__main__':
    m = int(sys.argv[1])
    graphs = json.load(open(sys.argv[2]))
    idx = json.loads(sys.argv[3]) if len(sys.argv) > 3 else list(range(len(graphs)))
    out = sys.argv[4] if len(sys.argv) > 4 else f'rank{m}.jsonl'
    with open(out, 'a') as f:
        for i in idx:
            t = time.time()
            try:
                st, cs, sv = search(m, graphs[i])
                rec = {'i': i, 'stats': dict(st), 'circles': dict(cs), 'survivors': sv[:3], 'sec': round(time.time() - t, 1)}
            except RuntimeError as e:
                rec = {'i': i, 'error': str(e), 'sec': round(time.time() - t, 1)}
            f.write(json.dumps(rec) + '\n')
            f.flush()
            print(json.dumps(rec), flush=True)
