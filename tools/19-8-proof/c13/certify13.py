"""Certified check: a 13-gon whose diameter graph is the step-6 star and whose distances take at
most 8 values is the regular 13-gon.

Model (D = 1).  Vertices p_0..p_12 in convex order, diameters {p_y, p_{y+6}}.  Walking the star
in the order y_t = 7t (mod 13), the steps v_t = p_{y_{t+1}} - p_{y_t} are unit vectors with
v_{t+1} = -e^{i g_{t+1}} v_t, g_t = apex angle at p_{y_t}.  Hence v_t = (-1)^t e^{i Gamma_t},
Gamma_t = g_1 + ... + g_t, and the star closes: sum_t v_t = 0 and sum_t g_t = pi.
Sides are 2 sin(g/2), and from each vertex the chain |p_y p_{y+k}|, k = 1..6, increases
strictly; with at most 8 distances the sides have rank <= 3, so the g_t take at most three
values ("letters").  For each word (letters in star order, up to rotation, reflection and
renaming), the letter values are pi/13 + x (x free for all letters but the last, which is fixed
by the angle sum).

A parameter box is discarded if (certified with arb balls):
  closure   0 is not in Re or Im of sum v_t;
  letters   some letter is <= 0 or >= pi/3 on the whole box;
  chain     some |p_y p_{y+k}|^2 - |p_y p_{y+k+1}|^2 (k = 1..5) is > 0 on the whole box;
  count     the 78 squared distances need at least 9 distinct values (interval stabbing).
Near x = 0 (the regular 13-gon), on B = [-eps, eps]^(k-1), every function phi with phi(0) = 0
satisfies phi(x) = grad phi(xi) . x; with u = x/|x|_inf on the boundary of the unit cube,
phi(x)/|x| lies in G_phi(B) . u.  A cone of directions is discarded if the closure is nonzero
there, or if (steps separated on B) the certified-distinct pairs within the steps force at least
9 values.  Everything left is reported.
"""
import sys, json, time, math
from itertools import combinations
import flint
from flint import arb, acb

flint.ctx.prec = 80
PI = arb.pi()
I = acb(0, 1)
Y = [(7 * t) % 13 for t in range(13)]                 # vertex index of star position t
POS = {y: t for t, y in enumerate(Y)}
PAIRS = [(i, j) for i in range(13) for j in range(i + 1, 13)]
STEP = {(i, j): min(j - i, 13 - (j - i)) for i, j in PAIRS}


def word_setup(w):
    letters = sorted(set(w))
    k = len(letters)
    cnt = [w.count(l) for l in letters]
    # g_t = pi/13 + sum_l M[t][l] x_l
    M = []
    for t in range(13):
        li = letters.index(w[t])
        row = [0] * (k - 1)
        if li < k - 1:
            row[li] = 1
        else:
            for l in range(k - 1):
                row[l] = -arb(cnt[l]) / cnt[-1]
        M.append(row)
    # Gamma_t = t*pi/13 + c_t . x   (Gamma_0 = 0; g_0 does not enter)
    C = [[0] * (k - 1)]
    for t in range(1, 13):
        C.append([C[-1][l] + M[t][l] for l in range(k - 1)])
    return k, M, C


def ball(lo, hi):
    lo, hi = arb(lo), arb(hi)
    return (lo + hi) / 2 + arb(0, ((hi - lo) / 2).upper())


def evaluate(k, M, C, X, grad=False):
    """X: list of arb (k-1 entries).  Returns letters, closure, positions (and gradients)."""
    gam = [arb(t) * PI / 13 + sum((C[t][l] * X[l] for l in range(k - 1)), arb(0)) for t in range(13)]
    v = [(acb(-1) ** t) * (I * gam[t]).exp() for t in range(13)]
    P = {}
    s = acb(0)
    for t in range(13):
        P[Y[t]] = s
        s = s + v[t]
    Z = s
    out = {'Z': Z, 'P': P, 'g': [PI / 13 + sum((M[t][l] * X[l] for l in range(k - 1)), arb(0)) for t in range(13)]}
    if grad:
        dv = [[I * C[t][l] * v[t] for l in range(k - 1)] for t in range(13)]
        dP = {}
        acc = [acb(0)] * (k - 1)
        for t in range(13):
            dP[Y[t]] = list(acc)
            acc = [acc[l] + dv[t][l] for l in range(k - 1)]
        out['dZ'] = acc
        out['dP'] = dP
    return out


def centered(k, M, C, bx):
    """Mean-value (centred) enclosures over the box bx = [(lo, hi), ...]:
    f(X) in f(m) + sum_l G_l(X) (X_l - m_l), G = interval gradient over X.
    Returns letters g_t, closure Z (acb) and squared distances D[p] (arb); D = 1 exactly on
    step-6 pairs (they are unit steps of the star)."""
    m = [arb((a + b) / 2) for a, b in bx]
    X = [ball(a, b) for a, b in bx]
    R = [X[l] - m[l] for l in range(k - 1)]
    e0 = evaluate(k, M, C, m, grad=False)
    e1 = evaluate(k, M, C, X, grad=True)
    Z = e0['Z'] + sum((e1['dZ'][l] * R[l] for l in range(k - 1)), acb(0))
    D = {}
    for (i, j) in PAIRS:
        if STEP[(i, j)] == 6:
            D[(i, j)] = arb(1)
            continue
        z0 = e0['P'][i] - e0['P'][j]
        z1 = e1['P'][i] - e1['P'][j]
        val = (z0.real * z0.real) + (z0.imag * z0.imag)
        for l in range(k - 1):
            gl = 2 * (z1.conjugate() * (e1['dP'][i][l] - e1['dP'][j][l])).real
            val = val + gl * R[l]
        D[(i, j)] = val
    g = [PI / 13 + sum((M[t][l] * X[l] for l in range(k - 1)), arb(0)) for t in range(13)]
    return g, Z, D, e1


def d2(P, i, j):
    z = P[i] - P[j]
    return (z.real * z.real) + (z.imag * z.imag)


def finite(a):
    return math.isfinite(float(a.lower())) and math.isfinite(float(a.upper()))


def stab(ivs):
    """Least number of distinct reals with one in each interval (0 if any bound is not finite,
    so that a NaN can never inflate the count)."""
    if not all(finite(x) for x in ivs):
        return 0
    count, last = 0, None
    for x in sorted(ivs, key=lambda b: float(b.upper())):
        if last is None or x.lower() > last:
            count += 1
            last = x.upper()
    return count


def box_test(k, M, C, bx):
    """Returns the name of a test that discards the box, or None."""
    g, Z, D, _ = centered(k, M, C, bx)
    if not Z.real.contains(0) or not Z.imag.contains(0):
        return 'closure'
    for gt in g:
        if gt <= 0 or gt >= PI / 3:          # arb comparisons are True only when certain
            return 'letters'
    for y in range(13):
        for s in range(1, 6):
            a = D[tuple(sorted((y, (y + s) % 13)))]
            b = D[tuple(sorted((y, (y + s + 1) % 13)))]
            if a - b > 0:
                return 'chain'
    if stab(list(D.values())) >= 9:
        return 'count'
    return None


def clique_lb(n, edges):
    adj = [0] * n
    for i, j in edges:
        adj[i] |= 1 << j; adj[j] |= 1 << i
    best = 0
    def rec(R, P):
        nonlocal best
        if not P:
            best = max(best, R); return
        while P:
            if R + bin(P).count('1') <= best: return
            low = P & -P; j = low.bit_length() - 1; P ^= low
            rec(R + 1, P & adj[j])
    rec(0, (1 << n) - 1)
    return best


def near_regular(k, M, C, eps):
    """Certify that no configuration with 0 < |x|_inf <= eps has closure 0 and <= 8 values.
    Returns (True, stats) or (False, list of unresolved direction cones)."""
    _, _, vals, e = centered(k, M, C, [(-eps, eps)] * (k - 1))
    P, dP, dZ = e['P'], e['dP'], e['dZ']
    hull = {}                    # float bounds, widened by 1e-12 (conversion error << 1e-12)
    for p, val in vals.items():
        s = STEP[p]
        if not finite(val):
            return False, 'non-finite enclosure'
        lo, hi = float(val.lower()) - 1e-12, float(val.upper()) + 1e-12
        a, b = hull.get(s, (lo, hi))
        hull[s] = (min(a, lo), max(b, hi))
    sep = all(hull[s][1] < hull[s + 1][0] for s in range(1, 6))
    if not sep:
        return False, 'steps not separated'
    # gradients of squared distances: 2 Re(conj(z) dz)
    grads = {}
    for (i, j) in PAIRS:
        if STEP[(i, j)] == 6:
            continue
        z = P[i] - P[j]
        grads[(i, j)] = [2 * (z.conjugate() * (dP[i][l] - dP[j][l])).real for l in range(k - 1)]
    bysteps = {s: [p for p in grads if STEP[p] == s] for s in range(1, 6)}

    def cone_ok(U):
        zr = sum((dZ[l].real * U[l] for l in range(k - 1)), arb(0))
        zi = sum((dZ[l].imag * U[l] for l in range(k - 1)), arb(0))
        if not zr.contains(0) or not zi.contains(0):
            return 'closure'
        total = 1
        for s in range(1, 6):
            ps = bysteps[s]
            edges = []
            for a, b in combinations(range(len(ps)), 2):
                dd = sum(((grads[ps[a]][l] - grads[ps[b]][l]) * U[l] for l in range(k - 1)), arb(0))
                if not dd.contains(0):
                    edges.append((a, b))
            total += max(1, clique_lb(len(ps), edges))
        return 'count' if total >= 9 else None

    if k == 2:
        bad = [u for u in (1, -1) if cone_ok([arb(u)]) is None]
        return (not bad), bad
    # k == 3: u on the boundary of [-1,1]^2, parametrised by the perimeter
    def U_of(a, b):           # perimeter parameter in [0, 8)
        side = int(a // 2)
        lo, hi = a - 2 * side - 1, b - 2 * side - 1
        t = ball(lo, hi)
        return [[arb(1), t], [-t, arb(1)], [arb(-1), -t], [t, arb(-1)]][side]
    todo = [(2 * s, 2 * s + 2) for s in range(4)]
    bad = []
    while todo:
        a, b = todo.pop()
        if cone_ok(U_of(a, b)) is not None:
            continue
        if b - a < 1e-4:
            bad.append((a, b)); continue
        m = (a + b) / 2
        todo += [(a, m), (m, b)]
    return (not bad), bad


def certify(w, eps=1e-3, min_width=1e-6):
    k, M, C = word_setup(w)
    ok_near, info = near_regular(k, M, C, eps)
    if not ok_near:
        return {'near': str(info)[:200]}
    lo, hi = -float(PI) / 13, float(PI) / 3 - float(PI) / 13
    stack = [[(lo, hi)] * (k - 1)]
    stats, left = {}, []
    while stack:
        bx = stack.pop()
        if all(-eps <= a and b <= eps for a, b in bx):
            stats['near'] = stats.get('near', 0) + 1
            continue
        r = box_test(k, M, C, bx)
        if r:
            stats[r] = stats.get(r, 0) + 1
            continue
        widths = [b - a for a, b in bx]
        if max(widths) < min_width:
            left.append(bx); continue
        l = widths.index(max(widths))
        a, b = bx[l]
        m = (a + b) / 2
        # split at 0 boundary of the near box when possible, so boxes fit inside [-eps, eps]
        for cut in (-eps, eps):
            if a < cut < b and (b - a) > 4 * eps:
                m = cut
        stack.append(bx[:l] + [(a, m)] + bx[l + 1:])
        stack.append(bx[:l] + [(m, b)] + bx[l + 1:])
    return {'stats': stats, 'left': left[:5], 'nleft': len(left)}


if __name__ == '__main__':
    words = json.load(open('words13.json'))
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    out = open(f'cert_{lo}_{hi}.jsonl', 'a')
    for i in range(lo, min(hi, len(words))):
        w = words[i]
        if len(set(w)) == 1:
            continue
        t = time.time()
        r = certify(w)
        r.update({'i': i, 'w': w, 'sec': round(time.time() - t, 1)})
        out.write(json.dumps(r) + '\n'); out.flush()
