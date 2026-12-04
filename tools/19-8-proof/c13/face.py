"""Corners at irrational points of a face of the letter domain.

On the face where letter l0 equals c0*pi (c0 = 0 or 1/3) the letters are affine in one free
letter y, so g_t = alpha_t pi + beta_t y and every quantity is an exact trig polynomial
    sum_omega c_omega e^{i omega y},   c_omega in Z[zeta_M], omega rational.
  face identities  d_p(y) = d_q(y) for all y (equal coefficient dictionaries); z_p = 0 for all y.
  closure          Z(y) = zeta_M^m conj(Z(y)) for all y (checked coefficientwise), so
                   F(y) = Re(e^{-i theta} Z(y)) with e^{2 i theta} = zeta_M^m is real and Z = e^{i theta} F.
                   A certified sign change of F on a tiny interval I gives an exact y* in I with Z = 0.
  cone step        as in corners.corner_cone, centred at the (unknown) point x* = x(y*), which lies in
                   the tiny box X0 = x(I); gradients over B = X0 + [-eps, eps].  Classes are the face
                   identity classes; classes whose hulls over B overlap are merged into one block, and
                   inside a block only pairs of the same face class can be certified distinct, so a
                   block contributes the largest clique of a single face class.  Covered region:
                   x* + [-eps, eps]^(k-1), which contains mid(X0) + [-(eps - rad X0), eps - rad X0]^(k-1).
"""
from fractions import Fraction
from functools import reduce
from itertools import combinations
import flint
from flint import arb, acb, fmpz_poly
from certify13 import word_setup, evaluate, PAIRS, STEP, Y, PI, ball, clique_lb, finite
from corners import Cyclo, lcm

flint.ctx.prec = 100


class TP:
    """Trig polynomial in y with coefficients in Z[zeta_M] (unreduced exponent lists of length M)."""
    def __init__(self, cy, d=None):
        self.cy = cy
        self.d = d or {}

    def add_term(self, omega, e, a=1):
        c = self.d.setdefault(omega, [0] * self.cy.M)
        c[e % self.cy.M] += a

    def __sub__(self, o):
        r = TP(self.cy, {w: list(c) for w, c in self.d.items()})
        for w, c in o.d.items():
            rc = r.d.setdefault(w, [0] * self.cy.M)
            for e, a in enumerate(c):
                rc[e] -= a
        return r

    def conj(self):
        return TP(self.cy, {-w: self.cy.conj(c) for w, c in self.d.items()})

    def mul(self, o):
        r = TP(self.cy)
        M = self.cy.M
        for w1, c1 in self.d.items():
            for w2, c2 in o.d.items():
                rc = r.d.setdefault(w1 + w2, [0] * M)
                for e1, a1 in enumerate(c1):
                    if a1:
                        for e2, a2 in enumerate(c2):
                            if a2:
                                rc[(e1 + e2) % M] += a1 * a2
        return r

    def times_zeta(self, m, gamma=Fraction(0)):
        """multiply by zeta_M^m e^{i gamma y}"""
        M = self.cy.M
        return TP(self.cy, {w + gamma: [c[(e - m) % M] for e in range(M)] for w, c in self.d.items()})

    def key(self):
        out = []
        for w in sorted(self.d):
            red = self.cy.red(self.d[w])
            if red:
                out.append((w, red))
        return tuple(out)


def face_setup(w, l0, c0):
    """Letters (sorted order) on the face letter[l0] = c0*pi as affine functions of y = letter[lf]."""
    L = sorted(set(w))
    k = len(L)
    cnt = [w.count(l) for l in L]
    assert k == 3
    lf = [l for l in range(3) if l != l0][0]
    lo = [l for l in range(3) if l not in (l0, lf)][0]
    # letter value = a*pi + b*y
    aff = {l0: (Fraction(c0), Fraction(0)), lf: (Fraction(0), Fraction(1)),
           lo: ((1 - cnt[l0] * Fraction(c0)) / cnt[lo], Fraction(-cnt[lf], cnt[lo]))}
    g = [aff[L.index(w[t])] for t in range(13)]
    A = [sum((g[s][0] for s in range(1, t + 1)), Fraction(0)) for t in range(13)]
    Bc = [sum((g[s][1] for s in range(1, t + 1)), Fraction(0)) for t in range(13)]
    den = reduce(lcm, [a.denominator for a in A] + [1])
    M = 2 * den
    cy = Cyclo(M)
    ex = [(t * den + int(A[t] * den)) % M for t in range(13)]
    return dict(L=L, cnt=cnt, lf=lf, lo=lo, l0=l0, aff=aff, A=A, B=Bc, M=M, cy=cy, ex=ex, g=g)


def face_exact(w, l0, c0):
    fs = face_setup(w, l0, c0)
    cy, ex, Bc = fs['cy'], fs['ex'], fs['B']
    Zt = TP(cy)
    Pt = {}
    acc = TP(cy)
    for t in range(13):
        Pt[Y[t]] = TP(cy, {w_: list(c) for w_, c in acc.d.items()})
        acc.add_term(Bc[t], ex[t])
        Zt.add_term(Bc[t], ex[t])
    keys, zkeys = {}, {}
    for (i, j) in PAIRS:
        z = Pt[i] - Pt[j]
        zkeys[(i, j)] = z.key()
        keys[(i, j)] = z.mul(z.conj()).key()
    Zc = Zt.conj()
    freqs = [w_ for w_, c in Zt.key()]
    sym = []
    if freqs:
        gamma = max(freqs) + min(freqs)
        sym = [(m, gamma) for m in range(cy.M) if (Zt - Zc.times_zeta(m, gamma)).key() == ()]
    return fs, keys, zkeys, Zt.key() == (), sym


def F_value(fs, y, sym):
    """Re(e^{-i theta(y)} Z(y)) with e^{2 i theta(y)} = zeta_M^m e^{i gamma y}, y an arb.
    Z = e^{2 i theta} conj(Z) identically, so e^{-i theta} Z is real and Z = e^{i theta} F."""
    m, gamma = sym
    I_ = acb(0, 1)
    s = acb(0)
    for t in range(13):
        Gam = arb(fs['A'][t].numerator) / fs['A'][t].denominator * PI + arb(fs['B'][t].numerator) / fs['B'][t].denominator * y
        s += (acb(-1) ** t) * (I_ * Gam).exp()
    theta = PI * m / fs['M'] + arb(gamma.numerator) / gamma.denominator * y / 2
    return (s * (-I_ * theta).exp()).real


def isolate(fs, m, y_approx, width=1e-14):
    """Certified sign change of F on [y1, y2] around y_approx; returns the arb ball for y*."""
    def sgn(y):
        v = F_value(fs, arb(y), m)
        if v > 0: return 1
        if v < 0: return -1
        return 0
    # Newton refinement in floats (only to find the interval; the certificate is the sign change)
    y = y_approx
    for _ in range(60):
        h = 1e-7
        f0 = float(F_value(fs, arb(y), m).mid()); f1 = float(F_value(fs, arb(y + h), m).mid())
        if f1 == f0: break
        y_new = y - f0 * h / (f1 - f0)
        if abs(y_new - y) < 1e-16: y = y_new; break
        y = y_new
    for wdt in (width, 1e-13, 1e-12, 1e-11, 1e-10):
        a, b = y - wdt, y + wdt
        sa, sb = sgn(a), sgn(b)
        if sa * sb == -1:
            return ball(a, b)
    return None


def x_of_y(fs, yb, k):
    """Parameter box x (letters minus pi/13, first k-1 letters in sorted order) for y in yb."""
    lam = {l: arb(fs['aff'][l][0].numerator) / fs['aff'][l][0].denominator * PI + arb(fs['aff'][l][1].numerator) / fs['aff'][l][1].denominator * yb
           for l in range(3)}
    return [lam[l] - PI / 13 for l in range(k - 1)], lam


def face_cone(w, l0, c0, y_approx, eps, max_depth=14, probe=None):
    k, M, C = word_setup(w)
    fs, keys, zkeys, Zzero, sym = face_exact(w, l0, c0)
    if Zzero:
        return False, 'closure vanishes identically on the face'
    if not sym:
        return False, 'no closure symmetry on the face'
    yb = isolate(fs, sym[0], y_approx)
    if yb is None:
        return False, 'no certified root on the face'
    X0, lam = x_of_y(fs, yb, k)
    rad = max(float(x.rad()) for x in X0)
    # letters exactly at 0 / pi/3 at x*: only letter l0 (the others must be strictly inside)
    for l in range(3):
        if l != l0 and not (lam[l] > 0 and lam[l] < PI / 3):
            return False, 'other letter not strictly inside (0, pi/3)'
    L = fs['L']
    zero_pos = [t for t in range(13) if L.index(w[t]) == l0] if c0 == 0 else []
    third_pos = [t for t in range(13) if L.index(w[t]) == l0] if c0 != 0 else []
    B = [X0[l] + arb(0, eps) for l in range(k - 1)]
    e0 = evaluate(k, M, C, X0)
    e1 = evaluate(k, M, C, B, grad=True)
    P0, P1, dP, dZ = e0['P'], e1['P'], e1['dP'], e1['dZ']
    zero_face = [p for p in PAIRS if zkeys[p] == ()]
    grads, W, hull = {}, {}, {}
    for p in PAIRS:
        i, j = p
        if STEP[p] == 6:
            grads[p] = [arb(0)] * (k - 1); hull[p] = (1.0, 1.0); continue
        z1 = P1[i] - P1[j]
        W[p] = [dP[i][l] - dP[j][l] for l in range(k - 1)]
        grads[p] = [2 * (z1.conjugate() * W[p][l]).real for l in range(k - 1)]
        z0 = P0[i] - P0[j]
        v0 = (z0.real * z0.real) + (z0.imag * z0.imag)
        spread = sum((abs(grads[p][l]) * eps for l in range(k - 1)), arb(0))
        lo_, hi_ = v0 - spread, v0 + spread
        if not (finite(lo_) and finite(hi_)):
            return False, 'non-finite enclosure'
        hull[p] = (float(lo_.lower()), float(hi_.upper()))
    cls = {}
    for p in PAIRS:
        cls.setdefault(keys[p], []).append(p)
    sub = []
    for key, ps in cls.items():
        lo_ = 0.0 if key == () else min(hull[p][0] for p in ps)
        hi_ = max(hull[p][1] for p in ps)
        sub.append([lo_, hi_, key, ps])
    sub.sort(key=lambda s: s[0])
    blocks = []
    for s in sub:
        if blocks and s[0] <= blocks[-1][1] + 1e-12:
            blocks[-1][1] = max(blocks[-1][1], s[1]); blocks[-1][2].append(s)
        else:
            blocks.append([s[0], s[1], [s]])

    def lin(vec, U):
        return sum((vec[l] * U[l] for l in range(k - 1)), arb(0))

    def clique_of(key, ps, U):
        if len(ps) == 1:
            return 1
        edges = []
        if key == ():
            mags = []
            for p in ps:
                zu = sum((W[p][l] * U[l] for l in range(k - 1)), acb(0))
                mags.append((zu.real * zu.real) + (zu.imag * zu.imag))
            for a, b in combinations(range(len(ps)), 2):
                if not (mags[a] - mags[b]).contains(0):
                    edges.append((a, b))
        else:
            for a, b in combinations(range(len(ps)), 2):
                dd = lin([grads[ps[a]][l] - grads[ps[b]][l] for l in range(k - 1)], U)
                if not dd.contains(0):
                    edges.append((a, b))
        return max(1, clique_lb(len(ps), edges))

    def cone_ok(U):
        for t in zero_pos:
            if lin(M[t], U) < 0:
                return 'feasible'
        for t in third_pos:
            if lin(M[t], U) > 0:
                return 'feasible'
        zr = sum((dZ[l].real * U[l] for l in range(k - 1)), arb(0))
        zi = sum((dZ[l].imag * U[l] for l in range(k - 1)), arb(0))
        if not zr.contains(0) or not zi.contains(0):
            return 'closure'
        total = 0
        for lo_, hi_, subs in blocks:
            total += max(clique_of(key, ps, U) for _, _, key, ps in subs)
            if total >= 9:
                return 'count'
        return None

    def U_of(a, b):
        side = int(a // 2)
        t = ball(a - 2 * side - 1, b - 2 * side - 1)
        return [[arb(1), t], [-t, arb(1)], [arb(-1), -t], [t, arb(-1)]][side]
    if probe is not None:
        return [(a, b, cone_ok(U_of(a, b))) for a, b in probe]
    stats, bad = {}, []
    todo = [(2 * s, 2 * s + 2, 0) for s in range(4)]
    while todo:
        a, b, dpt = todo.pop()
        r = cone_ok(U_of(a, b))
        if r is not None:
            stats[r] = stats.get(r, 0) + 1; continue
        if dpt >= max_depth:
            bad.append((a, b)); continue
        m = (a + b) / 2
        todo += [(a, m, dpt + 1), (m, b, dpt + 1)]
    xc = [float(x.mid()) for x in X0]
    info = {'stats': stats, 'y': str(yb), 'x': xc, 'eps_eff': eps - rad, 'blocks': len(blocks),
            'classes': len(sub), 'sym': sym[0]}
    return (not bad), (info if not bad else ('cones', bad[:6], len(bad), info))


if __name__ == '__main__':
    import json, math
    words = json.load(open('words13.json'))
    for i, yv in [(139, 0.13497), (671, 0.09943), (876, 0.127), (947, 0.11946)]:
        w = words[i]
        L = sorted(set(w)); cnt = [w.count(l) for l in L]
        l0 = cnt.index(max(cnt))
        fs = face_setup(w, l0, 0)
        print(i, w, cnt, 'free letter', fs['lf'])
        for eps in (1e-3, 1e-4, 1e-5):
            r = face_cone(w, l0, 0, yv * math.pi, eps)
            print('   eps', eps, r[0], str(r[1])[:220])
            if r[0]: break


def null_face_exact(w, l0, c0):
    """For a null face (Z = 0 identically on it): G' = sum_t D C_t[j] v_t on the face, a trig
    polynomial proportional to dZ/dx_j (dZ/dx_j = i G' / D), with j a coordinate moving letter l0.
    Returns fs, j, G' key, symmetry list."""
    fs = face_setup(w, l0, c0)
    cy, ex, Bc, L = fs['cy'], fs['ex'], fs['B'], fs['L']
    k = 3
    cnt = fs['cnt']
    Mq = []
    for t in range(13):
        li = L.index(w[t]); row = [Fraction(0)] * (k - 1)
        if li < k - 1: row[li] = Fraction(1)
        else:
            for l in range(k - 1): row[l] = Fraction(-cnt[l], cnt[-1])
        Mq.append(row)
    Cq = [[Fraction(0)] * (k - 1)]
    for t in range(1, 13):
        Cq.append([Cq[-1][l] + Mq[t][l] for l in range(k - 1)])
    rowl = Mq[w.index(L[l0])]
    j = next(jj for jj in range(k - 1) if rowl[jj] != 0)
    D = reduce(lcm, [c.denominator for row in Cq for c in row] + [1])
    Gt = TP(cy)
    for t in range(13):
        a = int(Cq[t][j] * D)
        if a:
            Gt.add_term(Bc[t], ex[t], a)
    Gc = Gt.conj()
    freqs = [w_ for w_, c in Gt.key()]
    sym = []
    if freqs:
        gamma = max(freqs) + min(freqs)
        sym = [(m, gamma) for m in range(cy.M) if (Gt - Gc.times_zeta(m, gamma)).key() == ()]
    return fs, j, Cq, D, Gt.key(), sym


def G_value(fs, Cq, D, j, y, sym):
    I_ = acb(0, 1)
    s = acb(0)
    for t in range(13):
        Gam = arb(fs['A'][t].numerator) / fs['A'][t].denominator * PI + arb(fs['B'][t].numerator) / fs['B'][t].denominator * y
        s += arb(int(Cq[t][j] * D)) * (acb(-1) ** t) * (I_ * Gam).exp()
    m, gamma = sym
    theta = PI * m / fs['M'] + arb(gamma.numerator) / gamma.denominator * y / 2
    return (s * (-I_ * theta).exp()).real


def null_face_cone(w, l0, c0, y_approx, eps, max_depth=14, probe=None):
    """Corner on a null face: valid solutions satisfy G = Z / s = 0 (s = letter_l0 - c0 pi != 0).
    G(x) = (1/M_j) int_0^1 dZ/dx_j(x - (1 - tau)(s/M_j) e_j) dtau; on the face G = dZ/dx_j / M_j.
    Exact root y* of G on the face (symmetry + sign change), then the cone argument with
    G(x) = r grad G(xi) . u, grad G in (1/M_j)[H_Z[j][m](BF) - [0,1](M_l[m]/M_j) H_Z[j][j](BF)]."""
    k, M, C = word_setup(w)
    fs, j, Cq, D, Gkey, sym = null_face_exact(w, l0, c0)
    _, keys, zkeys, Zzero, _ = face_exact(w, l0, c0)
    if not Zzero:
        return False, 'not a null face'
    if not sym:
        return False, 'no symmetry of G on the face'
    # root of G on the face
    def sgn(y):
        v = G_value(fs, Cq, D, j, arb(y), sym[0])
        return 1 if v > 0 else (-1 if v < 0 else 0)
    y = y_approx
    for _ in range(80):
        h = 1e-7
        f0 = float(G_value(fs, Cq, D, j, arb(y), sym[0]).mid()); f1 = float(G_value(fs, Cq, D, j, arb(y + h), sym[0]).mid())
        if f1 == f0: break
        yn = y - f0 * h / (f1 - f0)
        if abs(yn - y) < 1e-16: y = yn; break
        y = yn
    yb = None
    for wdt in (1e-14, 1e-13, 1e-12, 1e-11, 1e-10):
        if sgn(y - wdt) * sgn(y + wdt) == -1:
            yb = ball(y - wdt, y + wdt); break
    if yb is None:
        return False, 'no certified root of G on the face'
    X0, lam = x_of_y(fs, yb, k)
    rad = max(float(x.rad()) for x in X0)
    for l in range(3):
        if l != l0 and not (lam[l] > 0 and lam[l] < PI / 3):
            return False, 'other letter not strictly inside (0, pi/3)'
    L = fs['L']
    lpos = [t for t in range(13) if L.index(w[t]) == l0]
    zero_pos = lpos if c0 == 0 else []
    third_pos = lpos if c0 != 0 else []
    rowl = M[lpos[0]]
    Mj = arb(rowl[j])
    B = [X0[l] + arb(0, eps) for l in range(k - 1)]
    shift = eps * sum(abs(float(arb(rowl[m]).upper())) + 1e-15 for m in range(k - 1)) / abs(float(Mj.lower()))
    BF = list(B)
    BF[j] = X0[j] + arb(0, eps + shift * 1.0001)
    I_ = acb(0, 1)
    vF = [(acb(-1) ** t) * (I_ * (arb(t) * PI / 13 + sum((C[t][m] * BF[m] for m in range(k - 1)), arb(0)))).exp()
          for t in range(13)]
    HZ = [[sum((-(C[t][a] * C[t][b]) * vF[t] for t in range(13)), acb(0)) for b in range(k - 1)] for a in range(k - 1)]
    unit = arb(0.5)   # int_0^1 (1 - tau) H(path(tau)) dtau lies in (1/2) H(BF): weight >= 0, integral 1/2
    gG = [(HZ[j][m] - unit * (arb(rowl[m]) / Mj) * HZ[j][j]) / Mj for m in range(k - 1)]
    e0 = evaluate(k, M, C, X0)
    e1 = evaluate(k, M, C, B, grad=True)
    P0, P1, dP = e0['P'], e1['P'], e1['dP']
    grads, W, hull = {}, {}, {}
    for p in PAIRS:
        i, jj = p
        if STEP[p] == 6:
            grads[p] = [arb(0)] * (k - 1); hull[p] = (1.0, 1.0); continue
        z1 = P1[i] - P1[jj]
        W[p] = [dP[i][l] - dP[jj][l] for l in range(k - 1)]
        grads[p] = [2 * (z1.conjugate() * W[p][l]).real for l in range(k - 1)]
        z0 = P0[i] - P0[jj]
        v0 = (z0.real * z0.real) + (z0.imag * z0.imag)
        spread = sum((abs(grads[p][l]) * eps for l in range(k - 1)), arb(0))
        lo_, hi_ = v0 - spread, v0 + spread
        if not (finite(lo_) and finite(hi_)):
            return False, 'non-finite enclosure'
        hull[p] = (float(lo_.lower()), float(hi_.upper()))
    cls = {}
    for p in PAIRS:
        cls.setdefault(keys[p], []).append(p)
    sub = []
    for key, ps in cls.items():
        lo_ = 0.0 if key == () else min(hull[p][0] for p in ps)
        hi_ = max(hull[p][1] for p in ps)
        sub.append([lo_, hi_, key, ps])
    sub.sort(key=lambda s_: s_[0])
    blocks = []
    for s_ in sub:
        if blocks and s_[0] <= blocks[-1][1] + 1e-12:
            blocks[-1][1] = max(blocks[-1][1], s_[1]); blocks[-1][2].append(s_)
        else:
            blocks.append([s_[0], s_[1], [s_]])
    # face factors for pairs merged identically on this face (z_p = s Psi_p)
    eF = evaluate(k, M, C, BF, grad=True)
    Fmag = {}
    for p in PAIRS:
        if zkeys[p] == () and STEP[p] != 6:
            i, jj = p
            dz = eF['dP'][i][j] - eF['dP'][jj][j]
            Fmag[p] = ((dz.real * dz.real) + (dz.imag * dz.imag)) / (Mj * Mj)

    def lin(vec, U):
        return sum((vec[l] * U[l] for l in range(k - 1)), arb(0))

    def clique_of(key, ps, U):
        if len(ps) == 1:
            return 1
        edges = []
        if key == ():
            su = lin(rowl, U)
            vals = []
            for p in ps:
                zu = sum((W[p][l] * U[l] for l in range(k - 1)), acb(0))
                vals.append(((zu.real * zu.real) + (zu.imag * zu.imag), Fmag.get(p)))
            for a, b in combinations(range(len(ps)), 2):
                ga, fa = vals[a]; gb, fb = vals[b]
                ok = not (ga - gb).contains(0)
                if not ok and fa is not None and fb is not None:
                    ok = not (fa - fb).contains(0)
                if not ok and fa is not None:
                    ok = not ((su * su) * fa - gb).contains(0)
                if not ok and fb is not None:
                    ok = not (ga - (su * su) * fb).contains(0)
                if ok:
                    edges.append((a, b))
        else:
            for a, b in combinations(range(len(ps)), 2):
                dd = lin([grads[ps[a]][l] - grads[ps[b]][l] for l in range(k - 1)], U)
                if not dd.contains(0):
                    edges.append((a, b))
        return max(1, clique_lb(len(ps), edges))

    def cone_ok(U):
        for t in zero_pos:
            if lin(M[t], U) < 0:
                return 'feasible'
        for t in third_pos:
            if lin(M[t], U) > 0:
                return 'feasible'
        gu = sum((gG[l] * U[l] for l in range(k - 1)), acb(0))
        if not gu.real.contains(0) or not gu.imag.contains(0):
            return 'closureG'
        total = 0
        for lo_, hi_, subs in blocks:
            total += max(clique_of(key, ps, U) for _, _, key, ps in subs)
            if total >= 9:
                return 'count'
        return None

    def U_of(a, b):
        side = int(a // 2)
        t = ball(a - 2 * side - 1, b - 2 * side - 1)
        return [[arb(1), t], [-t, arb(1)], [arb(-1), -t], [t, arb(-1)]][side]
    if probe is not None:
        return [(a, b, cone_ok(U_of(a, b))) for a, b in probe]
    stats, bad = {}, []
    todo = [(2 * s_, 2 * s_ + 2, 0) for s_ in range(4)]
    while todo:
        a, b, dpt = todo.pop()
        r = cone_ok(U_of(a, b))
        if r is not None:
            stats[r] = stats.get(r, 0) + 1; continue
        if dpt >= max_depth:
            bad.append((a, b)); continue
        m = (a + b) / 2
        todo += [(a, m, dpt + 1), (m, b, dpt + 1)]
    xc = [float(x.mid()) for x in X0]
    info = {'stats': stats, 'y': str(yb), 'x': xc, 'eps_eff': eps - rad, 'blocks': len(blocks)}
    return (not bad), (info if not bad else ('cones', bad[:6], len(bad), info))
