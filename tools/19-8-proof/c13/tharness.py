"""Soundness checks for tangent.tangent_wedge.
(1) genuine solutions in the wedge: their kappa = sigma/rho^2 must lie in a strip not excluded by
    the closure enclosure;  (2) pairs certified distinct in a strip keep one sign of d_a - d_b at
    sampled feasible points of the strip region (50 digits; diameters = 1)."""
import sys, json, math, random
from fractions import Fraction as F
from mpmath import mp, mpf, mpc, exp, pi
from tangent import tangent_wedge
from corners import corner_x
import harness, numpy as np
mp.dps = 50
words = json.load(open('words13.json'))


def run(i, qs, l, eps, delta=1e-3, seed=3):
    w = words[i]; q = [F(x) for x in qs]; L = sorted(set(w)); cnt = [w.count(x) for x in L]
    xs = [mpf(f.numerator) / f.denominator * pi for f in corner_x(w, q)]
    rnd = random.Random(seed)
    # (1) solutions
    Zp = harness.model(w); xsf = np.array([float(x) for x in xs]); sols = []
    for _ in range(400):
        r0 = eps * 10 ** rnd.uniform(-3, 0)
        x0 = xsf + r0 * np.array([rnd.uniform(-1, 1), rnd.uniform(-1, 1)])
        x, res = harness.newton(Zp, x0, 3); lam = Zp(x)[2]
        if res < 1e-13 and min(lam) > 1e-12 and max(lam) < math.pi / 3 - 1e-12 and np.max(np.abs(x - xsf)) < eps:
            sols.append(x - xsf)
    bad1 = 0; inw = 0
    _, info0 = tangent_wedge(w, q, l, eps, delta, probe=[(0, 1)])
    for info in info0:
        uf = [float(x) for x in info['uf']]; j = info['j']; o = 1 - j
        for d in sols:
            rho = d[o] / uf[o]; sig = d[j] - rho * uf[j]
            if rho <= 0 or abs(sig) > delta * rho: continue
            inw += 1
            kap = sig / rho ** 2
            if abs(kap) > 1e6: continue
            _, inf2 = tangent_wedge(w, q, l, eps, delta, probe=[(abs(kap) * 0.999999 - 1e-12, abs(kap) * 1.000001 + 1e-12)])
            for inf in inf2:
                if [float(x) for x in inf['uf']] == uf and inf['res'][0][2]:
                    bad1 += 1
    # (2) edges in strips
    bad2 = checked = 0
    for _ in range(25):
        a = rnd.uniform(0, 5); wd = 10 ** rnd.uniform(-3, -1); a0, b0 = a, a + wd
        _, infos = tangent_wedge(w, q, l, eps, delta, probe=[(a0, b0)])
        for inf in infos:
            uf = [mpf(x.numerator) / x.denominator for x in inf['uf']]; j = inf['j']; ks = inf['ksign']
            _, _, excl, lg = inf['res'][0]
            signs = {}
            for _ in range(30):
                rho = mpf(inf['rho_max']) * mpf(10) ** rnd.uniform(-3, 0)
                kap = ks * mpf(rnd.uniform(a0, b0)); sig = kap * rho ** 2
                if abs(sig) > delta * rho: continue
                x = [xs[m] + rho * uf[m] + (sig if m == j else 0) for m in range(2)]
                lam = [x[0] + pi / 13, x[1] + pi / 13]; lam.append((pi - cnt[0] * lam[0] - cnt[1] * lam[1]) / cnt[2])
                if min(lam) <= 0 or max(lam) >= pi / 3: continue
                g = [lam[L.index(w[t])] for t in range(13)]
                G = mpf(0); s = mpc(0); P = [None] * 13
                for t in range(13):
                    if t > 0: G += g[t]
                    P[(7 * t) % 13] = s; s += (-1) ** t * exp(1j * G)
                dfun = lambda p: mpf(1) if min(p[1] - p[0], 13 - p[1] + p[0]) == 6 else abs(P[p[0]] - P[p[1]]) ** 2
                for ci, (zero, ps, edges) in enumerate(lg):
                    for ea, eb in edges:
                        checked += 1
                        df = dfun(ps[ea]) - dfun(ps[eb])
                        sg = 0 if abs(df) < mpf(10) ** -45 else (1 if df > 0 else -1)
                        kk = (ci, ea, eb)
                        if sg == 0 or (kk in signs and signs[kk] != sg): bad2 += 1
                        signs[kk] = sg
    return dict(solutions=len(sols), in_wedge=inw, closure_bad=bad1, edge_checks=checked, edge_bad=bad2)


if __name__ == '__main__':
    for i in (7624, 7605):
        print(i, run(i, ['0', '1/3', '0'], 0, 1e-3))
