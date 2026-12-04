"""Soundness harness for corners.corner_cone: find genuine closure solutions near a corner by
Newton's method and check that none of them lies in a direction cone excluded by the
feasibility, closure or second-order closure tests; report their distance counts."""
import json, math, sys, random
import numpy as np
from fractions import Fraction as F
from corners import corner_cone, corner_x

words = json.load(open('words13.json'))


def model(w):
    L = sorted(set(w)); cnt = [w.count(l) for l in L]
    def lam_of(x):
        vals = [math.pi / 13 + xi for xi in x]
        vals.append((math.pi - sum(c * v for c, v in zip(cnt, vals))) / cnt[-1])
        return vals
    def Zp(x):
        lam = lam_of(x)
        g = [lam[L.index(w[t])] for t in range(13)]
        Gam = np.cumsum([0] + g[1:]); v = (-1) ** np.arange(13) * np.exp(1j * np.array(Gam))
        P = np.zeros(13, complex); P[[(7 * t) % 13 for t in range(13)]] = np.r_[0, np.cumsum(v)[:-1]]
        return v.sum(), P, lam
    return Zp


def count(P, rel=1e-7):
    d = sorted(abs(P[i] - P[j]) for i in range(13) for j in range(i + 1, 13))
    return 1 + sum(1 for a, b in zip(d, d[1:]) if b - a > rel * b)


def newton(Zp, x, k):
    x = np.array(x, float)
    for _ in range(60):
        z = Zp(x)[0]
        if abs(z) < 1e-15:
            break
        J = np.zeros((2, k - 1)); h = 1e-8
        for l in range(k - 1):
            e = np.zeros(k - 1); e[l] = h
            dz = (Zp(x + e)[0] - Zp(x - e)[0]) / (2 * h)
            J[:, l] = [dz.real, dz.imag]
        step = np.linalg.lstsq(J, -np.array([z.real, z.imag]), rcond=None)[0]
        x = x + step
    return x, abs(Zp(x)[0])


def perim(u):
    u0, u1 = u
    if abs(u0 - 1) < 1e-9: return 1 + u1
    if abs(u1 - 1) < 1e-9: return 3 - u0
    if abs(u0 + 1) < 1e-9: return 5 - u1
    return 7 + u0


def check(i, q, eps, tries=300, seed=0):
    w = words[i]; k = len(set(w)); Zp = model(w)
    xs = np.array([math.pi * float(f) for f in corner_x(w, q)])
    rnd = random.Random(seed)
    sols = []
    for _ in range(tries):
        r0 = eps * 10 ** rnd.uniform(-3, 0)
        x0 = xs + r0 * np.array([rnd.uniform(-1, 1) for _ in range(k - 1)])
        x, res = newton(Zp, x0, k)
        d = x - xs; r = np.max(np.abs(d))
        if res > 1e-13 or r == 0 or r > eps or r < 1e-7:
            continue
        lam = Zp(x)[2]
        if min(lam) <= 1e-12 or max(lam) >= math.pi / 3 - 1e-12:
            continue                               # not a valid configuration
        u = d / r
        a = perim(u) if k == 3 else None
        sols.append((r, a, u, count(Zp(x)[1])))
    bad = []
    if k == 3 and sols:
        probes = [(max(0, a - 1e-6), min(8, a + 1e-6)) for _, a, _, _ in sols]
        verdicts = corner_cone(w, q, eps, probe=probes)
        for (r, a, u, c), (_, _, v) in zip(sols, verdicts):
            if v in ('feasible', 'closure', 'closure2', 'closure2s'):
                bad.append((r, a, v, c))
    return sols, bad


if __name__ == '__main__':
    cases = json.load(open(sys.argv[1]))
    for i, qs, eps in cases:
        q = [F(s) for s in qs]
        sols, bad = check(i, q, eps)
        mc = min((c for *_, c in sols), default=None)
        print(i, qs, eps, 'solutions', len(sols), 'min count', mc, 'BAD' if bad else 'ok', bad[:3])


def check_face(i, l0, y_approx, eps, tries=300, seed=0):
    from face import face_cone
    w = words[i]; k = len(set(w)); Zp = model(w)
    ok, info = face_cone(w, l0, 0, y_approx, eps)
    xs = np.array(info['x'] if ok else info[3]['x'])
    rnd = random.Random(seed)
    sols = []
    for _ in range(tries):
        r0 = eps * 10 ** rnd.uniform(-3, 0)
        x0 = xs + r0 * np.array([rnd.uniform(-1, 1) for _ in range(k - 1)])
        x, res = newton(Zp, x0, k)
        d = x - xs; r = np.max(np.abs(d))
        if res > 1e-13 or r == 0 or r > eps or r < 1e-7:
            continue
        lam = Zp(x)[2]
        if min(lam) <= 1e-12 or max(lam) >= math.pi / 3 - 1e-12:
            continue
        u = d / r
        sols.append((r, perim(u), u, count(Zp(x)[1])))
    bad = []
    if sols:
        verdicts = face_cone(w, l0, 0, y_approx, eps,
                             probe=[(max(0, a - 1e-6), min(8, a + 1e-6)) for _, a, _, _ in sols])
        for (r, a, u, c), (_, _, v) in zip(sols, verdicts):
            if v in ('feasible', 'closure'):
                bad.append((r, a, v, c))
    return ok, sols, bad
