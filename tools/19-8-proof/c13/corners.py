"""Local analysis at a degenerate corner x* of the parameter domain (a letter equal to 0 or pi/3).

At x* the letters are rational multiples of pi, so every quantity lives in Z[zeta_M].
  exact step   the closure Z(x*) is exactly 0, and the 78 squared distances at x* are grouped
               into classes of exactly equal values (reduction modulo the cyclotomic polynomial).
  cone step    on the box B = x* + [-eps, eps]^(k-1), every x != x* is x* + r u with
               r = |x - x*|_inf in (0, eps] and u on the boundary of the unit cube.  For a function
               phi with phi(x*) = 0, phi(x) = r grad phi(xi) . u with xi in B, so
               phi(x)/r lies in G_phi(B) . u (G = interval gradient over B).
               A cone of directions U is discarded if
                 feasibility  some letter that is 0 at x* has M_t . U < 0 (or one that is pi/3
                              has M_t . U > 0), certainly: the letter leaves (0, pi/3);
                 closure      0 is not in Re or Im of G_Z . U;
                 count        the certified-distinct pairs force at least 9 values.  Classes with
                              different exact values are certified separated on all of B (their
                              hulls over B are disjoint).  Inside a class with nonzero value, pairs
                              p, q are distinct when 0 is not in (G_p - G_q) . U.  In the class of
                              value 0 (merged vertices) the squared distance has zero gradient, so
                              z_p = P_i - P_j is used instead: z_p(x)/r lies in W_p . U (complex
                              gradient enclosure), and d_p/r^2 = |z_p/r|^2; p, q are distinct when
                              0 is not in |W_p U|^2 - |W_q U|^2.
               The count is the sum over classes of a clique lower bound in the graph of
               certified-distinct pairs (pairs in different classes are all distinct).
"""
from fractions import Fraction
from functools import reduce
from math import gcd
from itertools import combinations
import flint
from flint import arb, acb, fmpz_poly
from certify13 import (word_setup, evaluate, PAIRS, STEP, Y, PI, ball, clique_lb, finite)

flint.ctx.prec = 80


def lcm(a, b):
    return a * b // gcd(a, b)


def corner_x(w, q):
    """q: letter values as Fractions of pi, in the order sorted(set(w)).  Checks the angle sum."""
    L = sorted(set(w))
    cnt = [w.count(l) for l in L]
    assert sum(c * f for c, f in zip(cnt, q)) == 1, 'angle sum'
    return [f - Fraction(1, 13) for f in q[:-1]]          # x_l / pi


class Cyclo:
    """Arithmetic in Z[zeta_M], zeta_M = exp(2 pi i / M); elements are coefficient lists."""
    def __init__(self, M):
        self.M = M
        self.phi = fmpz_poly.cyclotomic(M)

    def mono(self, e):
        c = [0] * self.M
        c[e % self.M] = 1
        return c

    def red(self, c):
        r = fmpz_poly(c) % self.phi
        return tuple(int(x) for x in r.coeffs())

    def conj(self, c):
        out = [0] * self.M
        for e, a in enumerate(c):
            out[(-e) % self.M] += a
        return out

    def mul(self, a, b):
        p = fmpz_poly(a) * fmpz_poly(b)
        return list(int(x) for x in (p % self.phi).coeffs())


def exact_data(w, q):
    """Exact closure and classes of equal squared distances at the corner."""
    k, Mx, Cx = word_setup(w)
    L = sorted(set(w))
    g = [q[L.index(w[t])] for t in range(13)]                 # g_t / pi
    Gam = [sum(g[1:t + 1], Fraction(0)) for t in range(13)]   # Gamma_t / pi (g_0 not used)
    den = reduce(lcm, [x.denominator for x in Gam] + [1])
    M = 2 * den
    cy = Cyclo(M)
    # v_t = (-1)^t e^{i pi Gamma_t} = zeta_M^(t M/2 + Gamma_t M/2)
    ex = [(t * den + int(Gam[t] * den)) % M for t in range(13)]
    P = {}
    acc = [0] * M
    for t in range(13):
        P[Y[t]] = list(acc)
        acc[ex[t]] += 1
    Z = cy.red(acc)
    keys = {}
    for (i, j) in PAIRS:
        z = [a - b for a, b in zip(P[i], P[j])]
        keys[(i, j)] = cy.red(cy.mul(z, cy.conj(z)))
    # exact gradient of Z: dZ/dx_l = i * sum_t C_t[l] v_t; C_t exact rationals
    L_ = sorted(set(w))
    cnt = [w.count(l) for l in L_]
    kk = len(L_)
    Mq = []
    for t in range(13):
        li = L_.index(w[t])
        row = [Fraction(0)] * (kk - 1)
        if li < kk - 1:
            row[li] = Fraction(1)
        else:
            for l in range(kk - 1):
                row[l] = Fraction(-cnt[l], cnt[-1])
        Mq.append(row)
    Cq = [[Fraction(0)] * (kk - 1)]
    for t in range(1, 13):
        Cq.append([Cq[-1][l] + Mq[t][l] for l in range(kk - 1)])
    D = reduce(lcm, [c.denominator for row in Cq for c in row] + [1])
    a = []                                    # a_l = D * dZ/dx_l / i  in Z[zeta_M]
    for l in range(kk - 1):
        c = [0] * M
        for t in range(13):
            c[ex[t]] += int(Cq[t][l] * D)
        a.append(cy.red(c))
    # real rank of the gradient (as vectors in C = R^2): collinear iff Im(conj(a0) a1) = 0
    nz = [l for l in range(kk - 1) if any(a[l])]
    second = []                               # functionals n (as exponent-coefficient data) with grad f = 0
    if not nz:
        second = ['1', 'i']
    else:
        l0 = nz[0]
        ok = True
        for l in nz[1:]:
            x = cy.mul(list(cy.conj(list(a[l0]) + [0] * (M - len(a[l0])))), list(a[l]) + [0] * (M - len(a[l])))
            y = cy.mul(list(a[l0]) + [0] * (M - len(a[l0])), cy.conj(list(a[l]) + [0] * (M - len(a[l]))))
            if cy.red([p - q for p, q in zip(x + [0] * (M - len(x)), y + [0] * (M - len(y)))]):
                ok = False
        if ok:
            second = [('a', l0)]
    # sign tests: f = Re(conj(i a_l0) Z) has grad f(x*) = gamma / D with
    # gamma_l = Re(conj(a_l0) a_l).  If gamma = c * M_t for a position t whose letter is 0 (resp.
    # pi/3) at x*, then grad f(x*) . u has the sign sigma = sign(c) (resp. -sign(c)) for every
    # feasible direction u (M_t . u >= 0, resp. <= 0).  Checked exactly; sign(c) from the sign of
    # the nonzero real number gamma_l (certified numerically).
    signs = []
    if nz:
        l0 = nz[0]
        A0 = list(a[l0]) + [0] * (M - len(a[l0]))
        gam2 = []
        for l in range(kk - 1):
            Al = list(a[l]) + [0] * (M - len(a[l]))
            p = cy.mul(cy.conj(A0), Al)
            q = cy.mul(A0, cy.conj(Al))
            gam2.append([x + y for x, y in zip(p + [0] * (M - len(p)), q + [0] * (M - len(q)))])
        for t in range(13):
            if g[t] not in (0, Fraction(1, 3)):
                continue
            row = Mq[t]
            D2 = reduce(lcm, [x.denominator for x in row] + [1])
            ri = [int(x * D2) for x in row]
            par = True
            for l in range(kk - 1):
                for m in range(l + 1, kk - 1):
                    cross = [x * ri[m] - y * ri[l] for x, y in zip(gam2[l], gam2[m])]
                    if cy.red(cross):
                        par = False
            if not par:
                continue
            lnz = next((l for l in range(kk - 1) if ri[l] != 0), None)
            if lnz is None or not cy.red(gam2[lnz]):
                continue
            signs.append({'t': t, 'l0': l0, 'gam2': [cy.red(x) for x in gam2], 'row': ri,
                          'lnz': lnz, 'third': g[t] == Fraction(1, 3)})
    # exact gradients of positions: dP[y]/dx_l = i * gP[y][l] / D, gP in Z[zeta_M]
    gP = {}
    accg = [[0] * M for _ in range(kk - 1)]
    for t in range(13):
        gP[Y[t]] = [list(r) for r in accg]
        for l in range(kk - 1):
            accg[l][ex[t]] += int(Cq[t][l] * D)
    brow = {t: Mq[t] for t in range(13) if g[t] in (0, Fraction(1, 3))}
    return {'M': M, 'closure_zero': all(c == 0 for c in Z), 'keys': keys, 'g': g,
            'grad_exact': a, 'second': second, 'signs': signs, 'P': P, 'gP': gP, 'D': D,
            'brow': brow, 'cy': cy}


def corner_cone(w, q, eps, max_depth=14, probe=None, edge_log=None, wedges=()):
    """Returns (True, info) if no valid configuration with 0 < |x - x*|_inf <= eps has closure 0
    and at most 8 distinct distances; (False, reason) otherwise."""
    k, M, C = word_setup(w)
    xs = corner_x(w, q)
    ex = exact_data(w, q)
    if not ex['closure_zero']:
        return False, 'closure not exactly 0 at the corner'
    gfr = ex['g']
    zero_letters = [t for t in range(13) if gfr[t] == 0]
    third_letters = [t for t in range(13) if gfr[t] == Fraction(1, 3)]
    if not zero_letters and not third_letters:
        # interior point: x* itself is a configuration and must have at least 9 distances
        if len(set(ex['keys'].values())) < 9:
            return False, 'interior corner with fewer than 9 distances'
    x0 = [PI * arb(f.numerator) / f.denominator for f in xs]
    B = [x0[l] + arb(0, eps) for l in range(k - 1)]
    e0 = evaluate(k, M, C, x0)
    e1 = evaluate(k, M, C, B, grad=True)
    P0, P1, dP, dZ = e0['P'], e1['P'], e1['dP'], e1['dZ']
    # second-order closure functionals f = Re(conj(n) Z) with grad f(x*) = 0 exactly
    I_ = acb(0, 1)
    zeta = (2 * PI * I_ / ex['M']).exp()
    vB = [(acb(-1) ** t) * (I_ * (arb(t) * PI / 13 + sum((C[t][l] * B[l] for l in range(k - 1)), arb(0)))).exp()
          for t in range(13)]
    HZ = [[sum((-(C[t][l] * C[t][m]) * vB[t] for t in range(13)), acb(0)) for m in range(k - 1)]
          for l in range(k - 1)]
    funcs = []
    for item in ex['second']:
        if item == '1':
            n = acb(1)
        elif item == 'i':
            n = I_
        else:
            # dZ/dx_l = i a_l / D, so n = a_l is perpendicular to every column of grad Z(x*)
            # (all columns are real multiples of i a_l): Re(conj(a_l) i a_m) = -Im(conj(a_l) a_m) = 0
            a = ex['grad_exact'][item[1]]
            n = sum((acb(c) * zeta ** e for e, c in enumerate(a) if c), acb(0))
        funcs.append([[(n.conjugate() * HZ[l][m]).real for m in range(k - 1)] for l in range(k - 1)])
    # Hessians of positions over B: d2P[y]/dx_l dx_m = -sum_{s < pos(y)} C_s[l] C_s[m] v_s
    HP = {}
    acch = [[acb(0)] * (k - 1) for _ in range(k - 1)]
    for t in range(13):
        HP[Y[t]] = [list(r) for r in acch]
        acch = [[acch[l][m] - (C[t][l] * C[t][m]) * vB[t] for m in range(k - 1)] for l in range(k - 1)]
    cyx = ex['cy']
    Mx = ex['M']

    def Gvec(p):
        # G_l = conj(z) a_l - z conj(a_l) with dz/dx_l = i a_l / D;  d(d_p)/dx_l = i G_l / D.
        # Diameters are the constant 1 (as in the first-order test): zero gradient.
        if STEP[p] == 6:
            return [[0] * Mx for _ in range(k - 1)]
        i_, j_ = p
        z = [x - y for x, y in zip(ex['P'][i_], ex['P'][j_])]
        out = []
        for l in range(k - 1):
            al = [x - y for x, y in zip(ex['gP'][i_][l], ex['gP'][j_][l])]
            u1 = cyx.mul(cyx.conj(z), al)
            u2 = cyx.mul(z, cyx.conj(al))
            out.append([x - y for x, y in zip(u1 + [0] * (Mx - len(u1)), u2 + [0] * (Mx - len(u2)))])
        return out
    Gcache = {}

    def Hd(p):
        # Hessian of d_p over B: 2 Re(conj(dz_l) dz_m + conj(z) d2z_lm); diameters: 0
        if STEP[p] == 6:
            return [[arb(0)] * (k - 1) for _ in range(k - 1)]
        i_, j_ = p
        z1 = P1[i_] - P1[j_]
        Wp = [dP[i_][l] - dP[j_][l] for l in range(k - 1)]
        return [[2 * (Wp[l].conjugate() * Wp[m] + z1.conjugate() * (HP[i_][l][m] - HP[j_][l][m])).real
                 for m in range(k - 1)] for l in range(k - 1)]
    Hcache = {}

    def pair2(pa, pb):
        # (sigma, H) for the second-order test of phi = d_pa - d_pb, or None.  Needs
        # grad phi(x*) = c * M_t (exactly) for a boundary position t; sigma = sign of c on feasible u
        # (0 if c = 0).
        for p in (pa, pb):
            if p not in Gcache:
                Gcache[p] = Gvec(p)
            if p not in Hcache:
                Hcache[p] = Hd(p)
        dG = [cyx.red([x - y for x, y in zip(Gcache[pa][l], Gcache[pb][l])]) for l in range(k - 1)]
        H = [[Hcache[pa][l][m] - Hcache[pb][l][m] for m in range(k - 1)] for l in range(k - 1)]
        if not any(dG):
            return 0, H
        for t, row in ex['brow'].items():
            D2 = reduce(lcm, [x.denominator for x in row] + [1])
            ri = [int(x * D2) for x in row]
            ok = True
            for l in range(k - 1):
                for m in range(l + 1, k - 1):
                    A_ = list(dG[l]) + [0] * (Mx - len(dG[l]))
                    B_ = list(dG[m]) + [0] * (Mx - len(dG[m]))
                    if cyx.red([x * ri[m] - y * ri[l] for x, y in zip(A_, B_)]):
                        ok = False
            if not ok:
                continue
            lnz = next((l for l in range(k - 1) if ri[l] != 0 and dG[l]), None)
            if lnz is None:
                continue
            val = (I_ * sum((acb(c) * zeta ** e for e, c in enumerate(dG[lnz]) if c), acb(0))).real
            if val > 0:
                sc = 1
            elif val < 0:
                sc = -1
            else:
                continue
            sc *= 1 if ri[lnz] > 0 else -1
            third = ex['g'][t] == Fraction(1, 3)
            return (-sc if third else sc), H
        return None
    P2cache = {}
    sfuncs = []
    for sg in ex['signs']:
        a = ex['grad_exact'][sg['l0']]
        n = I_ * sum((acb(c) * zeta ** e for e, c in enumerate(a) if c), acb(0))
        gl = sum((acb(c) * zeta ** e for e, c in enumerate(sg['gam2'][sg['lnz']]) if c), acb(0)).real
        if gl > 0:
            sc = 1
        elif gl < 0:
            sc = -1
        else:
            continue
        sc *= 1 if sg['row'][sg['lnz']] > 0 else -1          # sign of c = gamma_l / M_t[l]
        sigma = -sc if sg['third'] else sc
        sfuncs.append((sigma, [[(n.conjugate() * HZ[l][m]).real for m in range(k - 1)]
                               for l in range(k - 1)]))
    # classes
    cls = {}
    for p in PAIRS:
        cls.setdefault(ex['keys'][p], []).append(p)
    zero_key = tuple()
    grads, W, hull = {}, {}, {}
    for p in PAIRS:
        i, j = p
        if STEP[p] == 6:
            grads[p] = [arb(0)] * (k - 1)
            hull[p] = (arb(1), arb(1))
            continue
        z1 = P1[i] - P1[j]
        W[p] = [dP[i][l] - dP[j][l] for l in range(k - 1)]
        grads[p] = [2 * (z1.conjugate() * W[p][l]).real for l in range(k - 1)]
        z0 = P0[i] - P0[j]
        v0 = (z0.real * z0.real) + (z0.imag * z0.imag)
        spread = sum((abs(grads[p][l]) * eps for l in range(k - 1)), arb(0))
        hull[p] = (v0 - spread, v0 + spread)
        if not (finite(hull[p][0]) and finite(hull[p][1])):
            return False, 'non-finite enclosure'
    # face factors for merged pairs: for a letter l that is 0 at x*, pairs with z_p = 0 identically
    # on the face {letter_l = 0} satisfy z_p(x) = (s / M_l[j]) dz_p/dx_j(xi) with s = M_l.(x - x*),
    # xi on the segment from x to its projection x - (s / M_l[j]) e_j onto the face (inside BF).
    Fopts = {}                                # pair -> list of (face id, |Psi|^2 enclosure, grad |Psi|^2 enclosure)
    Frows = {}
    Fexact = {}
    from face import face_exact
    Lw = sorted(set(w))
    for l in range(k):
        if q[l] != 0 or k != 3:
            continue
        try:
            _, _, zk, _, _ = face_exact(w, l, 0)
        except AssertionError:
            continue
        t0 = w.index(Lw[l])
        row = M[t0]
        j = next(jj for jj in range(k - 1) if not arb(row[jj]).contains(0))
        # projection of B onto the face along e_j moves x_j by s / M_l[j], |s| <= eps * sum |M_l|
        shift = eps * sum(abs(float(arb(row[m]).upper())) + 1e-15 for m in range(k - 1)) / abs(float(arb(row[j]).lower()))
        BF = list(B)
        BF[j] = x0[j] + arb(0, eps + shift * 1.0001)
        eF = evaluate(k, M, C, BF, grad=True)
        # Hessians of positions over BF
        vF = [(acb(-1) ** t) * (acb(0, 1) * (arb(t) * PI / 13 + sum((C[t][m] * BF[m] for m in range(k - 1)), arb(0)))).exp()
              for t in range(13)]
        HPF = {}
        acch = [[acb(0)] * (k - 1) for _ in range(k - 1)]
        for t in range(13):
            HPF[Y[t]] = [list(rr) for rr in acch]
            acch = [[acch[a_][b_] - (C[t][a_] * C[t][b_]) * vF[t] for b_ in range(k - 1)] for a_ in range(k - 1)]
        Frows[l] = (row, j)
        Mj = arb(row[j])
        for p in PAIRS:
            if zk[p] == () and STEP[p] != 6:
                i_, j_ = p
                dz = eF['dP'][i_][j] - eF['dP'][j_][j]
                mag = ((dz.real * dz.real) + (dz.imag * dz.imag)) / (Mj * Mj)
                # Psi_p = z_p / s = (1/M_j) int_0^1 dz_p/dx_j(x - (1 - tau)(s/M_j) e_j) dtau
                # grad Psi_p in (1/M_j) [Hz[j][m] - [0,1] (M_l[m]/M_j) Hz[j][j]]
                Hz = [[HPF[i_][a_][b_] - HPF[j_][a_][b_] for b_ in range(k - 1)] for a_ in range(k - 1)]
                unit = arb(0.5)   # int_0^1 (1 - tau) H(path(tau)) dtau lies in (1/2) H(BF): weight >= 0, integral 1/2
                gPsi = [(Hz[j][m] - unit * (arb(row[m]) / Mj) * Hz[j][j]) / Mj for m in range(k - 1)]
                Psi = dz / Mj
                gmag = [2 * (Psi.conjugate() * gPsi[m]).real for m in range(k - 1)]
                Fopts.setdefault(p, []).append((l, mag, gmag))
        # exact |a_{p,j}|^2 for equality of leading factors (dz_p/dx_j(x*) = i a_{p,j} / D)
        cyx_ = ex['cy']
        for p in PAIRS:
            if zk[p] == () and STEP[p] != 6:
                i_, j_ = p
                al = [x_ - y_ for x_, y_ in zip(ex['gP'][i_][j], ex['gP'][j_][j])]
                Fexact[(l, p)] = cyx_.red(cyx_.mul(cyx_.conj(al), al))
    # order classes by value and check separation on B
    order = []
    for key, ps in cls.items():
        lo = min((hull[p][0] for p in ps), key=lambda a: float(a.lower()))
        hi = max((hull[p][1] for p in ps), key=lambda a: float(a.upper()))
        lo = min(float(hull[p][0].lower()) for p in ps)
        hi = max(float(hull[p][1].upper()) for p in ps)
        if key == zero_key:
            lo = 0.0
        order.append((lo, hi, key, ps))
    order.sort()
    for a, b in zip(order, order[1:]):
        if not a[1] < b[0] - 1e-12:
            return False, f'classes not separated on B (eps={eps})'
    nclass = len(order)

    def lin(vec, U):
        return sum((vec[l] * U[l] for l in range(k - 1)), arb(0))

    def cone_ok(U):
        if edge_log is not None:
            return count_only(U)
        for (uf_, j_, delta_) in wedges:
            from tangent import in_wedge
            if in_wedge(U, uf_, j_, delta_):
                return 'tangent'
        for t in zero_letters:
            if lin(M[t], U) < 0:
                return 'feasible'
        for t in third_letters:
            if lin(M[t], U) > 0:
                return 'feasible'
        zr = sum((dZ[l].real * U[l] for l in range(k - 1)), arb(0))
        zi = sum((dZ[l].imag * U[l] for l in range(k - 1)), arb(0))
        if not zr.contains(0) or not zi.contains(0):
            return 'closure'
        for Hf in funcs:
            qf = sum((Hf[l][m] * U[l] * U[m] for l in range(k - 1) for m in range(k - 1)), arb(0))
            if not qf.contains(0):
                return 'closure2'
        for sigma, Hf in sfuncs:
            qf = sum((Hf[l][m] * U[l] * U[m] for l in range(k - 1) for m in range(k - 1)), arb(0))
            if (sigma > 0 and qf > 0) or (sigma < 0 and qf < 0):
                return 'closure2s'
        return count_only(U)

    def count_only(U):
        total = 0
        for lo, hi, key, ps in order:
            if len(ps) == 1:
                total += 1
                continue
            edges = []
            if key == zero_key:
                # options for d_p / r^2: generic |W_p . U|^2, and per face l: (M_l . U)^2 * Fmag
                opts = []
                for p in ps:
                    zu = sum((W[p][l] * U[l] for l in range(k - 1)), acb(0))
                    o = [(None, (zu.real * zu.real) + (zu.imag * zu.imag), None)]
                    for l, mag, gmag in Fopts.get(p, []):
                        su = lin(Frows[l][0], U)
                        o.append((l, (su * su) * mag, (mag, gmag, p)))
                    opts.append(o)
                for a, b in combinations(range(len(ps)), 2):
                    dist = False
                    for la, va, ma in opts[a]:
                        for lb, vb, mb in opts[b]:
                            if la is not None and la == lb:
                                # same face: d_a - d_b = s^2 (|Psi_a|^2 - |Psi_b|^2), s != 0 for valid x
                                if not (ma[0] - mb[0]).contains(0):
                                    dist = True
                                elif Fexact[(la, ma[2])] == Fexact[(lb, mb[2])]:
                                    # equal at x* exactly: |Psi_a|^2 - |Psi_b|^2 = r grad(.)(xi) . u
                                    gd = lin([ma[1][m] - mb[1][m] for m in range(k - 1)], U)
                                    if not gd.contains(0):
                                        dist = True
                            elif not (va - vb).contains(0):
                                dist = True
                            if dist: break
                        if dist: break
                    if dist:
                        edges.append((a, b))
            else:
                for a, b in combinations(range(len(ps)), 2):
                    dd = lin([grads[ps[a]][l] - grads[ps[b]][l] for l in range(k - 1)], U)
                    if not dd.contains(0):
                        edges.append((a, b))
                        continue
                    key2 = (ps[a], ps[b])
                    if key2 not in P2cache:
                        P2cache[key2] = pair2(ps[a], ps[b])
                    t2 = P2cache[key2]
                    if t2 is None:
                        continue
                    sigma, H = t2
                    qf = sum((H[l][m] * U[l] * U[m] for l in range(k - 1) for m in range(k - 1)), arb(0))
                    if (sigma == 0 and not qf.contains(0)) or (sigma > 0 and qf > 0) or (sigma < 0 and qf < 0):
                        edges.append((a, b))
            if edge_log is not None:
                edge_log.append((key == zero_key, list(ps), list(edges)))
            total += max(1, clique_lb(len(ps), edges))
            if total >= 9 and edge_log is None:
                return 'count'
        return 'count' if total >= 9 else None

    stats = {}
    if k == 2:
        bad = []
        for u in (1, -1):
            r = cone_ok([arb(u)])
            if r is None:
                bad.append(u)
            else:
                stats[r] = stats.get(r, 0) + 1
        return (not bad), (stats if not bad else ('cones', bad, nclass))

    def U_of(a, b):
        side = int(a // 2)
        t = ball(a - 2 * side - 1, b - 2 * side - 1)
        return [[arb(1), t], [-t, arb(1)], [arb(-1), -t], [t, arb(-1)]][side]
    if probe is not None:
        return [(a, b, cone_ok(U_of(a, b))) for a, b in probe]
    todo = [(2 * s, 2 * s + 2, 0) for s in range(4)]
    bad = []
    while todo:
        a, b, dpt = todo.pop()
        r = cone_ok(U_of(a, b))
        if r is not None:
            stats[r] = stats.get(r, 0) + 1
            continue
        if dpt >= max_depth:
            bad.append((a, b)); continue
        m = (a + b) / 2
        todo += [(a, m, dpt + 1), (m, b, dpt + 1)]
    return (not bad), (stats if not bad else ('cones', bad[:6], len(bad), nclass))


if __name__ == '__main__':
    import json, sys
    words = json.load(open('words13.json'))
    tests = [(2, ['1/11', '0']), (8, ['0', '1/3', '1/3']), (45, None)]
    w = words[2]
    print(w, corner_cone(w, [Fraction(1, 11), Fraction(0)], 1e-3))
    w = words[8]
    print(w, corner_cone(w, [Fraction(0), Fraction(1, 3), Fraction(1, 3)], 1e-3))
