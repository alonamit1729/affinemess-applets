"""Blow-up test in a thin wedge around a face direction at an exact corner x*.

Setting: letter l is 0 at x* (face {letter_l = 0}, row M_l), u_f is the face direction
(M_l . u_f = 0, rational, on the boundary of the unit square), j is a coordinate with
M_l[j] != 0 and o the other one (u_f[o] != 0).  Every x near x* is x* + rho u_f + sigma e_j with
rho = (x - x*)[o] / u_f[o]; feasibility (letter_l >= 0) is s = M_l[j] sigma >= 0.
The wedge T = {rho > 0, |sigma| <= delta rho} inside the box x* + [-eps, eps]^2 is covered by
kappa = sigma / rho^2 (sign of M_l[j]):

  closure   Z(x) = Z(x* + rho u_f) + sigma dZ/dx_j(xi), and Z(x* + rho u_f) = rho^2/2 Z_ff(xi')
            because Z(x*) = 0 and dZ/du_f(x*) = 0 exactly; so Z/rho^2 in 1/2 Z_ff + kappa Z_j and,
            for |kappa| >= K, Z/sigma in (1/kappa) 1/2 Z_ff + Z_j.
  pairs     phi = d_p - d_q with phi(x*) = 0 (same exact class):
              if dphi/du_f(x*) != 0: phi/rho = grad phi(xi).(u_f + kappa rho e_j);
              if dphi/du_f(x*) = 0 exactly: phi/rho^2 in kappa phi_j(x*) + 1/2 [H_ff + 2 kappa rho H_fj + (kappa rho)^2 H_jj].
  merged    z_p(x*) = 0:  F (z_p = 0 identically on the face): d/rho^4 = kappa^2 |dz/dx_j(xi)|^2;
            T2 (dz/du_f(x*) = 0 exactly): z/rho^2 in kappa z_j(x*) + 1/2[...], d/rho^4 = |.|^2;
            T1 (otherwise): d/rho^2 = |grad z(xi).(u_f + kappa rho e_j)|^2.
            Different scales are compared after multiplying rho^4-type enclosures by [0, rho_max^2].
All enclosures are over the box BT, which contains T and the segments used.  Exactness of every
"= 0 exactly" premise is checked in Z[zeta_M].  A kappa-interval is cleared by the closure or by
at least 9 certified-distinct values (classes are separated exactly as in corners.corner_cone).
"""
from fractions import Fraction
from itertools import combinations
from functools import reduce
import flint
from flint import arb, acb
from certify13 import word_setup, evaluate, PAIRS, STEP, Y, PI, ball, clique_lb, finite
from corners import exact_data, corner_x, lcm
from face import face_exact

flint.ctx.prec = 100


def tangent_wedge(w, q, l, eps, delta=1e-3, K=None, min_kw=1e-9, max_iv=4000, probe=None):
    k, M, C = word_setup(w)
    assert k == 3
    ex = exact_data(w, q)
    if not ex['closure_zero']:      # guard added 20 Nov 2026 (referee); certify2 only calls this after
        return False, 'closure not exactly zero at the corner'   # corner_cone has checked it, so no effect
    cy, Mx, D = ex['cy'], ex['M'], ex['D']
    L = sorted(set(w))
    t_l = w.index(L[l])
    # exact rational row of letter l (same as in exact_data)
    cnt = [w.count(x) for x in L]
    if l < k - 1:
        rowq = [Fraction(1) if m == l else Fraction(0) for m in range(k - 1)]
    else:
        rowq = [Fraction(-cnt[m], cnt[-1]) for m in range(k - 1)]
    if q[l] != 0:
        return False, 'letter is not 0 at x*'
    uf = [-rowq[1], rowq[0]]
    mx = max(abs(x) for x in uf)
    uf = [x / mx for x in uf]
    out = []
    for sgn in (1, -1):
        ufs = [sgn * x for x in uf]
        ok, info = _one(w, q, l, ufs, rowq, eps, delta, K, min_kw, max_iv, k, M, C, ex, probe)
        if probe is not None:
            out.append(info); continue
        if not ok:
            return False, info
        out.append(info)
    return True, out


def _one(w, q, l, uf, rowq, eps, delta, K, min_kw, max_iv, k, M, C, ex, probe=None):
    cy, Mx, D = ex['cy'], ex['M'], ex['D']
    j = next(m for m in range(k - 1) if rowq[m] != 0)
    o = 1 - j
    I_ = acb(0, 1)
    zeta = (2 * PI * I_ / Mx).exp()

    def num(c):
        return sum((acb(a) * zeta ** e for e, a in enumerate(c) if a), acb(0))
    ufd = reduce(lcm, [x.denominator for x in uf] + [1])
    ufi = [int(x * ufd) for x in uf]

    def dir_exact(vecs):
        # sum_l uf[l] * vecs[l] (vecs: exact coefficient lists), reduced
        acc = [0] * Mx
        for l_, v in enumerate(vecs):
            for e, a in enumerate(v):
                acc[e] += ufi[l_] * a
        return cy.red(acc)
    # premise: dZ/du_f(x*) = 0 exactly
    if dir_exact([list(a) + [0] * (Mx - len(a)) for a in ex['grad_exact']]):
        return False, 'dZ/du_f(x*) != 0'
    xs = [PI * arb(f.numerator) / f.denominator for f in corner_x(w, q)]
    rho_max = arb(eps) / abs(arb(uf[o].numerator) / uf[o].denominator)
    epsT = float((rho_max * (1 + delta) + eps).upper()) * 1.01
    BT = [xs[m] + arb(0, epsT) for m in range(k - 1)]
    eT = evaluate(k, M, C, BT, grad=True)
    e0 = evaluate(k, M, C, xs, grad=True)
    vT = [(acb(-1) ** t) * (I_ * (arb(t) * PI / 13 + sum((C[t][m] * BT[m] for m in range(k - 1)), arb(0)))).exp()
          for t in range(13)]
    HZ = [[sum((-(C[t][a] * C[t][b]) * vT[t] for t in range(13)), acb(0)) for b in range(k - 1)] for a in range(k - 1)]
    HP = {}
    acch = [[acb(0)] * (k - 1) for _ in range(k - 1)]
    for t in range(13):
        HP[Y[t]] = [list(r) for r in acch]
        acch = [[acch[a][b] - (C[t][a] * C[t][b]) * vT[t] for b in range(k - 1)] for a in range(k - 1)]
    U = [arb(x.numerator) / x.denominator for x in uf]

    def quad(H, a, b):     # a^T H b
        return sum((H[m][n] * a[m] * b[n] for m in range(k - 1) for n in range(k - 1)), H[0][0] * 0)
    ej = [arb(1) if m == j else arb(0) for m in range(k - 1)]
    Zff = quad(HZ, U, U)
    Zj = eT['dZ'][j]
    Mj = arb(rowq[j].numerator) / rowq[j].denominator
    ksign = 1 if rowq[j] > 0 else -1          # sigma has the sign of M_l[j]
    rho_iv = arb(0, 1) * rho_max               # rho in [-rho_max, rho_max] contains (0, rho_max]
    rho_iv = (rho_iv + rho_max) / 2            # [0, rho_max]
    # exact classes and pair data
    keys = ex['keys']
    cls = {}
    for p in PAIRS:
        cls.setdefault(keys[p], []).append(p)
    zero_key = tuple()
    _, _, zk, _, _ = face_exact(w, l, 0)
    P0, PT, dPT, dP0 = e0['P'], eT['P'], eT['dP'], e0['dP']

    def zinfo(p):
        i_, jj = p
        z = PT[i_] - PT[jj]
        gz = [dPT[i_][m] - dPT[jj][m] for m in range(k - 1)]
        Hz = [[HP[i_][a][b] - HP[jj][a][b] for b in range(k - 1)] for a in range(k - 1)]
        return z, gz, Hz
    Gc = {}

    def Gvec(p):
        if p in Gc:
            return Gc[p]
        if STEP[p] == 6:
            Gc[p] = None; return None
        i_, jj = p
        z = [x - y for x, y in zip(ex['P'][i_], ex['P'][jj])]
        outv = []
        for m in range(k - 1):
            al = [x - y for x, y in zip(ex['gP'][i_][m], ex['gP'][jj][m])]
            u1 = cy.mul(cy.conj(z), al); u2 = cy.mul(z, cy.conj(al))
            outv.append([x - y for x, y in zip(u1 + [0] * (Mx - len(u1)), u2 + [0] * (Mx - len(u2)))])
        Gc[p] = outv
        return outv
    pdata = {}
    for p in PAIRS:
        if STEP[p] == 6:
            pdata[p] = None
            continue
        z, gz, Hz = zinfo(p)
        gd = [2 * (z.conjugate() * gz[m]).real for m in range(k - 1)]
        Hd = [[2 * (gz[a].conjugate() * gz[b] + z.conjugate() * Hz[a][b]).real for b in range(k - 1)]
              for a in range(k - 1)]
        pdata[p] = dict(z=z, gz=gz, Hz=Hz, gd=gd, Hd=Hd)
    # hulls over BT for class separation
    hull = {}
    for p in PAIRS:
        if STEP[p] == 6:
            hull[p] = (1.0, 1.0); continue
        z0 = P0[p[0]] - P0[p[1]]
        v0 = z0.real * z0.real + z0.imag * z0.imag
        spread = sum((abs(pdata[p]['gd'][m]) * epsT for m in range(k - 1)), arb(0))
        lo, hi = v0 - spread, v0 + spread
        if not (finite(lo) and finite(hi)):
            return False, 'non-finite'
        hull[p] = (float(lo.lower()), float(hi.upper()))
    order = []
    for key, ps in cls.items():
        lo = 0.0 if key == zero_key else min(hull[p][0] for p in ps)
        hi = max(hull[p][1] for p in ps)
        order.append((lo, hi, key, ps))
    order.sort()
    for a, b in zip(order, order[1:]):
        if not a[1] < b[0] - 1e-12:
            return False, 'classes not separated on BT'
    # exact directional data
    zgradexact = {}
    for p in PAIRS:
        if STEP[p] == 6:
            continue
        i_, jj = p
        al = [[x - y for x, y in zip(ex['gP'][i_][m], ex['gP'][jj][m])] for m in range(k - 1)]
        zgradexact[p] = dir_exact(al) == ()        # dz_p/du_f(x*) = 0 exactly
    zj0 = {p: (dP0[p[0]][j] - dP0[p[1]][j]) for p in PAIRS if STEP[p] != 6}

    def phi_flat(pa, pb):
        # d(d_pa - d_pb)/du_f(x*) = 0 exactly?  (diameters: constant 1, zero gradient)
        ga, gb = Gvec(pa), Gvec(pb)
        zero = [[0] * Mx for _ in range(k - 1)]
        ga = ga or zero; gb = gb or zero
        return dir_exact([[x - y for x, y in zip(ga[m], gb[m])] for m in range(k - 1)]) == ()
    flat_cache = {}

    def dphi_j0(pa, pb):
        def dj(p):
            if STEP[p] == 6:
                return arb(0)
            z0 = P0[p[0]] - P0[p[1]]
            return 2 * (z0.conjugate() * zj0[p]).real
        return dj(pa) - dj(pb)

    def H_of(p):
        if STEP[p] == 6:
            return [[arb(0)] * (k - 1) for _ in range(k - 1)]
        return pdata[p]['Hd']

    def g_of(p):
        if STEP[p] == 6:
            return [arb(0)] * (k - 1)
        return pdata[p]['gd']

    def strip_count(Ik, log=None):
        kr = Ik * rho_iv                        # kappa * rho, rho in [0, rho_max]
        dirv = [U[m] + kr * ej[m] for m in range(k - 1)]
        total = 0
        for lo, hi, key, ps in order:
            if len(ps) == 1:
                total += 1; continue
            edges = []
            if key != zero_key:
                for a, b in combinations(range(len(ps)), 2):
                    pa, pb = ps[a], ps[b]
                    ck = (pa, pb)
                    if ck not in flat_cache:
                        flat_cache[ck] = phi_flat(pa, pb)
                    ga, gb = g_of(pa), g_of(pb)
                    if not flat_cache[ck]:
                        v = sum(((ga[m] - gb[m]) * dirv[m] for m in range(k - 1)), arb(0))
                    else:
                        Ha, Hb = H_of(pa), H_of(pb)
                        H = [[Ha[x][y] - Hb[x][y] for y in range(k - 1)] for x in range(k - 1)]
                        v = Ik * dphi_j0(pa, pb) + (quad(H, U, U) + 2 * kr * quad(H, U, ej) + kr * kr * quad(H, ej, ej)) / 2
                    if not v.contains(0):
                        edges.append((a, b))
            else:
                reps = []                       # (scale 2 or 4, enclosure of d/rho^scale)
                for p in ps:
                    dd = pdata[p]
                    if zk[p] == ():
                        zj = dd['gz'][j]
                        reps.append((4, (Ik * Ik) * (zj.real * zj.real + zj.imag * zj.imag), ('F', zj)))
                    elif zgradexact[p]:
                        Hz = dd['Hz']
                        qz = (quad(Hz, U, U) + 2 * kr * quad(Hz, U, ej) + kr * kr * quad(Hz, ej, ej)) / 2
                        zz = Ik * zj0[p] + qz
                        reps.append((4, zz.real * zz.real + zz.imag * zz.imag, None))
                    else:
                        zz = sum((dd['gz'][m] * dirv[m] for m in range(k - 1)), acb(0))
                        reps.append((2, zz.real * zz.real + zz.imag * zz.imag, None))
                r2 = rho_iv * rho_iv
                for a, b in combinations(range(len(ps)), 2):
                    sa, va, fa = reps[a]; sb, vb, fb = reps[b]
                    if sa == sb:
                        okd = not (va - vb).contains(0)
                        if not okd and fa and fb:
                            ma = fa[1].real * fa[1].real + fa[1].imag * fa[1].imag
                            mb = fb[1].real * fb[1].real + fb[1].imag * fb[1].imag
                            okd = not (ma - mb).contains(0)      # kappa^2 common, kappa != 0
                    elif sa == 4:
                        okd = not (va * r2 - vb).contains(0)
                    else:
                        okd = not (va - vb * r2).contains(0)
                    if okd:
                        edges.append((a, b))
            if log is not None:
                log.append((key == zero_key, list(ps), list(edges)))
            total += max(1, clique_lb(len(ps), edges))
            if total >= 9 and log is None:
                return True
        return total >= 9

    if K is None:
        # K with |Zff| / (2 K) < min |Zj|: then the tail is excluded by the closure
        zjmin = float((abs(Zj)).lower())
        zff = float(abs(Zff).upper())
        if zjmin <= 0:
            return False, 'Z_j not bounded away from 0'
        K = 2 * zff / zjmin + 1.0
    # tail |kappa| >= K
    tail = arb(0, 1) / K
    tail = ksign * (tail + arb(1) / K) / 2      # 1/kappa in sign(M_l[j]) [0, 1/K]
    E = tail * Zff / 2 + Zj
    if E.real.contains(0) and E.imag.contains(0):
        return False, 'tail not excluded'
    if probe is not None:
        res = []
        for a, b in probe:
            Ik = ksign * ball(a, b)
            E = Zff / 2 + Ik * Zj
            excl = (not E.real.contains(0)) or (not E.imag.contains(0))
            lg = []
            strip_count(Ik, lg)
            res.append((a, b, excl, lg))
        return True, {'uf': uf, 'j': j, 'ksign': ksign, 'rho_max': float(rho_max.upper()), 'res': res}
    stats = {'closure': 0, 'count': 0}
    todo = [(0.0, K)]
    n = 0
    while todo:
        a, b = todo.pop()
        n += 1
        if n > max_iv:
            return False, ('too many kappa intervals', a, b)
        Ik = ksign * ball(a, b)
        E = Zff / 2 + Ik * Zj
        if not E.real.contains(0) or not E.imag.contains(0):
            stats['closure'] += 1; continue
        if strip_count(Ik):
            stats['count'] += 1; continue
        if b - a < min_kw:
            return False, ('kappa interval not cleared', a, b)
        m = (a + b) / 2
        todo += [(a, m), (m, b)]
    return True, {'uf': [str(x) for x in uf], 'j': j, 'K': K, 'stats': stats, 'delta': delta, 'eps': eps}


def in_wedge(U, uf, j, delta):
    """Is the direction cone U (interval vector) inside {rho > 0, |sigma| <= delta rho}?"""
    o = 1 - j
    ufo = arb(uf[o].numerator) / uf[o].denominator
    ufj = arb(uf[j].numerator) / uf[j].denominator
    rho = U[o] / ufo
    sig = U[j] - rho * ufj
    return bool(rho > 0) and bool(abs(sig) < delta * rho)
