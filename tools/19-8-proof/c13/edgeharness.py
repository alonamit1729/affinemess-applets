"""Edge-level soundness test: every pair certified distinct inside a direction cone must be
distinct at sampled feasible points of that cone (computed with 50-digit arithmetic)."""
import json, sys, random
from fractions import Fraction as F
from mpmath import mp, mpf, exp, pi, mpc
from corners import corner_cone, corner_x
mp.dps = 50
words = json.load(open('words13.json'))


FOCUS = []
FAILS = []


def run(i, qs, eps, ncones=40, npts=25, seed=1):
    w = words[i]; q = [F(x) for x in qs]
    L = sorted(set(w)); cnt = [w.count(l) for l in L]; k = len(L)
    xs = [mpf(f.numerator) / f.denominator * pi for f in corner_x(w, q)]
    rnd = random.Random(seed)
    bad = checked = 0
    for c in range(ncones):
        a = (rnd.choice(FOCUS) + rnd.uniform(-0.01, 0.01)) % 8 if (FOCUS and rnd.random() < 0.7) else rnd.uniform(0, 8)
        if k == 3:
            wdt = 10 ** rnd.uniform(-5, -2)
            a0, b0 = max(0, a - wdt), min(8, a + wdt)
            log = []
            corner_cone(w, q, eps, probe=[(a0, b0)], edge_log=log)
        else:
            continue
        signs = {}
        for _ in range(npts):
            t = rnd.uniform(a0, b0); r = mpf(eps) * mpf(10) ** rnd.uniform(-4, 0)
            side = min(3, int(t // 2)); tt = mpf(t - 2 * side - 1)
            u = [(1, tt), (-tt, 1), (-1, -tt), (tt, -1)][side]
            x = [xs[0] + r * u[0], xs[1] + r * u[1]]
            lam = [x[0] + pi / 13, x[1] + pi / 13]
            lam.append((pi - cnt[0] * lam[0] - cnt[1] * lam[1]) / cnt[2])
            if min(lam) <= 0 or max(lam) >= pi / 3:
                continue                       # infeasible: claims need not hold
            g = [lam[L.index(w[tt_])] for tt_ in range(13)]
            G = mpf(0); s = mpc(0); P = [None] * 13
            for tt_ in range(13):
                if tt_ > 0: G += g[tt_]
                P[(7 * tt_) % 13] = s; s += (-1) ** tt_ * exp(1j * G)
            # diameters are exactly 1 for closed configurations (the claims are used only there;
            # at non-closed sample points the closing step (0, 6) is not a unit step)
            d = lambda p: mpf(1) if min(p[1] - p[0], 13 - p[1] + p[0]) == 6 else abs(P[p[0]] - P[p[1]]) ** 2
            for ci, (zero, ps, edges) in enumerate(log):
                for ea, eb in edges:
                    checked += 1
                    diff = d(ps[ea]) - d(ps[eb])
                    sg = 0 if abs(diff) < mpf('1e-40') else (1 if diff > 0 else -1)
                    key = (ci, ea, eb)
                    if sg == 0 or (key in signs and signs[key] != sg):
                        bad += 1
                        if len(FAILS) < 50:
                            FAILS.append(dict(cone=(a0, b0), t=t, r=float(r), zero=zero,
                                              pa=ps[ea], pb=ps[eb], diff=float(diff), prev=signs.get(key)))
                    signs[key] = sg
    return checked, bad


if __name__ == '__main__':
    for i, qs, eps, foc in json.load(open(sys.argv[1])):
        FOCUS[:] = foc
        print(i, qs, eps, 'edge checks, failures:', run(i, qs, eps))
