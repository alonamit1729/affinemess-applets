"""Independent check: can m diameter endpoints with a given diameter graph occur in a planar set
with exactly eight distances?  (m = 14, 15; the graphs come from thrackles.py.)

Model.  Endpoints p_0..p_{m-1} in strictly convex position, in cyclic order.  The eight
distances are d_1 < ... < d_8 = D; each pair gets a rank r in 1..8, with r = 8 exactly on the
diameter graph.  Squared distances are prefix sums s_r = x_1 + ... + x_r of positive gaps x_i.

Rules (all necessary conditions):
 (B) Bisector rule.  For a pair {a, b} the perpendicular bisector is a line that separates a and
     b, so it meets each of the two boundary arcs from a to b exactly once, and is not a side.
     Along each arc, from a to b, sign(|x-a| - |x-b|) is therefore -,...,-, at most one 0,
     +,...,+.  In ranks: sign(r(x,a) - r(x,b)).
 (S) Same side.  Two points c, d strictly inside the same arc between j and k lie on the same
     side of the line jk.  If r(j,c) = r(j,d) and r(k,c) = r(k,d), then c = d: impossible.
     If r(j,c) = r(k,d) and r(k,c) = r(j,d), the triangles jkc and kjd are congruent and
     j, k, d, c form an isosceles trapezoid: the four points are concyclic.
 (G) Planarity.  For four points with all six ranks known, the 3x3 Gram determinant of the
     vectors from one of them vanishes: a cubic in x_1..x_8.  Factors with all coefficients
     of one sign are dropped (they are positive for positive x).  Any rational combination of
     these equations must vanish; a combination (row of the reduced echelon form) that is
     nonzero with all coefficients of one sign is a contradiction.  Optionally the same with
     every equation multiplied by every x_i (degree 4).
 (C) Circles found by (S) are merged when they share three points.  A circle with eight or
     more endpoints ends the branch, but only modulo the external "circle bound"; such
     terminals are counted separately, with the size of the circle.
"""
import sys, json, time
from collections import Counter
from functools import lru_cache
from itertools import combinations
import flint

M8 = 8
import os
CIRCLES_EARLY = os.environ.get('CIRCLES', 'early') == 'early'
LIFT_ALWAYS = os.environ.get('LIFT', '0') == '1'


class Problem:
    def __init__(self, m, edges):
        self.m = m
        self.pairs = list(combinations(range(m), 2))
        self.pid = {p: i for i, p in enumerate(self.pairs)}
        E = {tuple(sorted(e)) for e in edges}
        self.dom0 = [frozenset([8]) if p in E else frozenset(range(1, 8)) for p in self.pairs]
        # arcs: for each pair (a, b), the two lists of vertices strictly between, from a to b
        self.arcs = []
        for a, b in self.pairs:
            arc1 = list(range(a + 1, b))
            arc2 = [(a - t) % m for t in range(1, m - (b - a))]
            for arc in (arc1, arc2):
                if arc:
                    self.arcs.append((a, b, arc))
        self.watch = {}            # pair index -> arc constraints that mention it
        for k, (a, b, arc) in enumerate(self.arcs):
            for x in arc:
                for y in (a, b):
                    self.watch.setdefault(self.p(x, y), []).append(k)

    def p(self, i, j):
        return self.pid[(i, j) if i < j else (j, i)]


# ---- rule (B): propagate one arc constraint ---------------------------------------------
NEG, ZERO, POS = 0, 1, 2


def signs_possible(A, B):
    s = set()
    if min(A) < max(B): s.add(NEG)
    if A & B: s.add(ZERO)
    if max(A) > min(B): s.add(POS)
    return s


def arc_feasible(S):
    """S: list of sets of possible signs.  Monotone -,0,+ with at most one 0.  Returns the list
    of feasible signs per position (or None if infeasible)."""
    n = len(S)
    # state: (cls, zeros) with cls 0 = still negative, 1 = just had zero, 2 = positive
    fw = [set() for _ in range(n + 1)]
    fw[0] = {(NEG, 0)}
    for i in range(n):
        for cls, z in fw[i]:
            for s in S[i]:
                if s == NEG and cls == NEG:
                    fw[i + 1].add((NEG, z))
                elif s == ZERO and cls == NEG and z == 0:
                    fw[i + 1].add((ZERO, 1))
                elif s == POS:
                    fw[i + 1].add((POS, z))
    if not fw[n]:
        return None
    bw = [set() for _ in range(n + 1)]
    bw[n] = set(fw[n])
    feas = [set() for _ in range(n)]
    for i in range(n - 1, -1, -1):
        for cls, z in fw[i]:
            for s in S[i]:
                nxt = None
                if s == NEG and cls == NEG: nxt = (NEG, z)
                elif s == ZERO and cls == NEG and z == 0: nxt = (ZERO, 1)
                elif s == POS: nxt = (POS, z)
                if nxt is not None and nxt in bw[i + 1]:
                    feas[i].add(s)
                    bw[i].add((cls, z))
    return feas


def restrict(A, B, allowed):
    """Shrink domains A (= r(x,a)) and B (= r(x,b)) to values compatible with some sign in
    `allowed` (sign of A - B)."""
    def ok(u, v):
        s = NEG if u < v else ZERO if u == v else POS
        return s in allowed
    A2 = frozenset(u for u in A if any(ok(u, v) for v in B))
    B2 = frozenset(v for v in B if any(ok(u, v) for u in A2))
    return A2, B2


def propagate(P, dom, changed=None):
    """Fixpoint of rule (B).  dom: list of frozensets (modified in place).  Returns False on
    contradiction."""
    queue = list(range(len(P.arcs))) if changed is None else sorted(
        {k for c in changed for k in P.watch.get(c, ())})
    inq = set(queue)
    while queue:
        k = queue.pop()
        inq.discard(k)
        a, b, arc = P.arcs[k]
        S = [signs_possible(dom[P.p(x, a)], dom[P.p(x, b)]) for x in arc]
        if any(not s for s in S):
            return False
        feas = arc_feasible(S)
        if feas is None:
            return False
        for x, f in zip(arc, feas):
            ia, ib = P.p(x, a), P.p(x, b)
            A2, B2 = restrict(dom[ia], dom[ib], f)
            if not A2 or not B2:
                return False
            for i, new in ((ia, A2), (ib, B2)):
                if new != dom[i]:
                    dom[i] = new
                    for k2 in P.watch.get(i, ()):
                        if k2 not in inq:
                            inq.add(k2); queue.append(k2)
    return True


# ---- rule (S) and (C) -----------------------------------------------------------------------
_SS_CACHE = {}


def _ss_tuples(P):
    """(j,c), (k,c), (j,d), (k,d) pair indices and the circle {j,k,c,d}, for every base pair
    {j,k} and every two points c, d strictly inside one arc between j and k."""
    key = id(P)
    if key not in _SS_CACHE:
        m, T = P.m, []
        for j, k in P.pairs:
            for arc in (list(range(j + 1, k)), [x for x in range(m) if not j <= x <= k]):
                for c, d in combinations(arc, 2):
                    T.append((P.p(j, c), P.p(k, c), P.p(j, d), P.p(k, d), (j, k, c, d)))
        _SS_CACHE[key] = (P, T)
    return _SS_CACHE[key][1]


def same_side(P, dom):
    """Returns ('contradiction', None) or ('ok', list of merged circles)."""
    fixed = [next(iter(d)) if len(d) == 1 else None for d in dom]
    circles = []
    for a, b, c, d, quad in _ss_tuples(P):
        jc, kc, jd, kd = fixed[a], fixed[b], fixed[c], fixed[d]
        if jc is None or kc is None or jd is None or kd is None:
            continue
        if jc == jd and kc == kd:
            return 'contradiction', None
        if jc == kd and kc == jd:
            circles.append(set(quad))
    merged = []
    for S in circles:
        S = set(S)
        while True:
            hit = [i for i, T in enumerate(merged) if len(S & T) >= 3]
            if not hit:
                break
            for i in reversed(hit):
                S |= merged.pop(i)
        merged.append(S)
    return 'ok', merged


# ---- rule (G) ------------------------------------------------------------------------------
CTX = flint.fmpz_mpoly_ctx.get(('x', M8), 'lex')
X = CTX.gens()
S = [None] + [sum(X[:r], CTX.from_dict({})) for r in range(1, M8 + 1)]   # S[r] = x1+..+xr


@lru_cache(maxsize=None)
def gram_poly(r):
    """r = ranks of (ab, ac, ad, bc, bd, cd).  8 * det of the Gram matrix of b-a, c-a, d-a."""
    ab, ac, ad, bc, bd, cd = (S[t] for t in r)
    g11, g22, g33 = 2 * ab, 2 * ac, 2 * ad
    g12, g13, g23 = ab + ac - bc, ab + ad - bd, ac + ad - cd
    det = (g11 * (g22 * g33 - g23 * g23) - g12 * (g12 * g33 - g23 * g13)
           + g13 * (g12 * g23 - g22 * g13))
    if det == 0:
        return ()
    c, facs = det.factor()
    keep = []
    for f, e in facs:
        coeffs = [int(v) for v in f.to_dict().values()]
        if all(v > 0 for v in coeffs) or all(v < 0 for v in coeffs):
            continue                       # positive (or negative) for positive x
        keep.append(f)
    if not keep:
        return None                        # det is nonzero of one sign: contradiction
    q = keep[0]
    for f in keep[1:]:
        q = q * f
    # python-flint 0.9.0 leaks memory in to_dict()/str(): convert once, here (cached)
    return (tuple(sorted((tuple(int(e) for e in mono), int(v)) for mono, v in q.to_dict().items())),)


def one_sign(row):
    nz = [v for v in row if v != 0]
    return nz and (all(v > 0 for v in nz) or all(v < 0 for v in nz))


def gram_test(P, dom, lift=False):
    """True if the planarity equations of the fully ranked quadruples are contradictory."""
    m = P.m
    fixed = [next(iter(d)) if len(d) == 1 else None for d in dom]
    polys = []
    for a, b, c, d in combinations(range(m), 4):
        r = tuple(fixed[P.p(i, j)] for i, j in ((a, b), (a, c), (a, d), (b, c), (b, d), (c, d)))
        if None in r:
            continue
        g = gram_poly(r)
        if g is None:
            return True
        if g:
            polys.append(g[0])
    if not polys:
        return False
    if lift:
        lifted = []
        for p in polys:
            for i in range(M8):
                lifted.append(tuple(sorted((tuple(e + (1 if k == i else 0) for k, e in enumerate(mono)), v)
                                           for mono, v in p)))
        polys = lifted
    polys = list(set(polys))
    monos = sorted({mono for p in polys for mono, _ in p})
    col = {mono: i for i, mono in enumerate(monos)}
    rows = []
    for p in polys:
        row = [0] * len(monos)
        for mono, v in p:
            row[col[mono]] = v
        rows.append(row)
        if one_sign(row):
            return True
    A = flint.fmpq_mat(len(rows), len(monos), [v for row in rows for v in row])
    R, rank = A.rref()
    for i in range(rank):
        if one_sign([R[i, j] for j in range(len(monos))]):
            return True
    return False


# ---- search ---------------------------------------------------------------------------------
def solve(m, edges, node_limit=10 ** 6, lift_at_leaves=True):
    P = Problem(m, edges)
    stats = Counter()
    circle_sizes = Counter()
    leaves = []
    circle_leaves = []

    def node(dom, changed):
        stats['nodes'] += 1
        if stats['nodes'] > node_limit:
            raise RuntimeError('node limit')
        if not propagate(P, dom, changed):
            stats['bisector'] += 1
            return
        verdict, circles = same_side(P, dom)
        if verdict == 'contradiction':
            stats['same-side'] += 1
            return
        if gram_test(P, dom):
            stats['gram'] += 1
            return
        big = max((len(c) for c in circles), default=0)
        if CIRCLES_EARLY and big >= 8:
            stats['circle>=8'] += 1
            circle_sizes[big] += 1
            return
        if LIFT_ALWAYS and gram_test(P, dom, lift=True):
            stats['gram-lift'] += 1
            return
        open_ = [i for i, d in enumerate(dom) if len(d) > 1]
        if not open_:
            if lift_at_leaves and not LIFT_ALWAYS and gram_test(P, dom, lift=True):
                stats['gram-lift'] += 1
                return
            if big >= 8:
                stats['circle>=8 at leaf'] += 1
                circle_sizes[big] += 1
                if len(circle_leaves) < 200:
                    circle_leaves.append(([sorted(d)[0] for d in dom], [sorted(c) for c in circles if len(c) >= 8]))
                return
            stats['SURVIVOR'] += 1
            if len(leaves) < 50:
                leaves.append([sorted(d)[0] for d in dom])
            return
        i = min(open_, key=lambda j: (len(dom[j]), j))
        for v in sorted(dom[i]):
            d2 = list(dom)
            d2[i] = frozenset([v])
            node(d2, [i])

    node(list(P.dom0), None)
    solve.circle_leaves = circle_leaves
    return stats, circle_sizes, leaves


if __name__ == '__main__':
    m = int(sys.argv[1])
    lo, hi = int(sys.argv[2]), int(sys.argv[3])
    graphs = json.load(open(f'survivors{m}.json'))
    out = open(f'result{m}_{lo}_{hi}_{os.environ.get("CIRCLES", "early")}{os.environ.get("LIFT", "0")}.jsonl', 'a')
    for i in range(lo, min(hi, len(graphs))):
        t = time.time()
        try:
            st, cs, leaves = solve(m, graphs[i])
            rec = {'i': i, 'stats': dict(st), 'circles': dict(cs), 'survivors': leaves[:5],
                   'sec': round(time.time() - t, 1)}
        except RuntimeError as e:
            rec = {'i': i, 'error': str(e), 'sec': round(time.time() - t, 1)}
        out.write(json.dumps(rec) + '\n'); out.flush()
        print(rec['i'], rec.get('stats'), rec.get('circles'), rec.get('error', ''), rec['sec'],
              flush=True)
