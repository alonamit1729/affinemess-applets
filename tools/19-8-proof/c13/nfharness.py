"""Soundness check for face.null_face_cone: genuine solutions of G = Z/s = 0 with s > 0 near the
corner (50-digit Newton) must not lie in cones excluded by feasibility or the G-closure test."""
import sys, json, math, random
from mpmath import mp, mpf, mpc, exp, pi, findroot
from face import null_face_cone
import harness
mp.dps = 50
words = json.load(open('words13.json'))


def run(i, l0, yv, eps, tries=80, seed=1):
    w = words[i]; L = sorted(set(w)); cnt = [w.count(l) for l in L]
    ok, info = null_face_cone(w, l0, 0, yv * math.pi, eps)
    xs = info['x'] if ok else info[3]['x']
    def Z(a, b):
        lam = [a, b, (pi - cnt[0] * a - cnt[1] * b) / cnt[2]]
        g = [lam[L.index(w[t])] for t in range(13)]
        G = mpf(0); s = mpc(0)
        for t in range(13):
            if t > 0: G += g[t]
            s += (-1) ** t * exp(1j * G)
        return s, lam
    def Gf(a, b):
        z, lam = Z(a, b); return z / lam[l0]
    x0 = [mpf(xs[0]) + pi / 13, mpf(xs[1]) + pi / 13]
    rnd = random.Random(seed); sols = []
    for _ in range(tries):
        r = mpf(eps) * mpf(10) ** rnd.uniform(-2.5, 0)
        a = x0[0] + r * rnd.uniform(-1, 1); b = x0[1] + r * rnd.uniform(-1, 1)
        if Z(a, b)[1][l0] <= 0: continue
        try:
            sol = findroot(lambda a, b: [Gf(a, b).real, Gf(a, b).imag], (a, b), tol=mpf(10) ** -40)
        except Exception:
            continue
        lam = Z(sol[0], sol[1])[1]
        d = [float(sol[0] - x0[0]), float(sol[1] - x0[1])]
        rr = max(abs(d[0]), abs(d[1]))
        if min(lam) > 0 and max(lam) < pi / 3 and 1e-9 < rr < eps:
            sols.append((rr, harness.perim([d[0] / rr, d[1] / rr])))
    bad = []
    if sols:
        v = null_face_cone(w, l0, 0, yv * math.pi, eps, probe=[(max(0, a - 1e-6), min(8, a + 1e-6)) for _, a in sols])
        bad = [(s, x[2]) for s, x in zip(sols, v) if x[2] in ('feasible', 'closureG')]
    return ok, len(sols), bad


if __name__ == '__main__':
    for i, l0, yv in [(10045, 2, 0.086236), (3115, 0, 0.086236), (7466, 2, 0.121037), (7951, 2, 0.149438)]:
        print(i, run(i, l0, yv, 1e-3))
