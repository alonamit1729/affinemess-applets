# Sanity check of the apex-angle model of a 13-gon whose diameter graph is the step-6 star.
import numpy as np, itertools
rng = np.random.default_rng(1)
def build(g):
    """g[t] = apex angle at p_{y_t}, y_t = 7t mod 13.  Returns points p_0..p_12 (complex)."""
    v = [1 + 0j]
    for t in range(1, 13):
        v.append(-np.exp(1j * g[t]) * v[-1])
    P = np.zeros(13, complex); pos = 0j
    for t in range(13):
        P[(7 * t) % 13] = pos; pos += v[t]
    return P, abs(pos)          # closure error = |sum v|
# a random genuine Reuleaux 13-gon: perturb the regular one and re-solve closure by moving two angles
from scipy.optimize import fsolve
g0 = np.full(13, np.pi / 13)
pert = g0 + 0.01 * rng.standard_normal(13)
def F(x):
    g = pert.copy(); g[3], g[8] = x
    g[0] = np.pi - (g.sum() - g[0])
    P, _ = build(g); s = sum(np.exp(1j * np.cumsum(np.r_[0, g[1:13]])) * (-1) ** np.arange(13))
    return [s.real, s.imag]
x = fsolve(F, [pert[3], pert[8]]); g = pert.copy(); g[3], g[8] = x; g[0] = np.pi - (g.sum() - g[0])
P, err = build(g)
D = np.abs(P[:, None] - P[None, :])
print('closure', err, 'sum g - pi', g.sum() - np.pi)
print('diameter pairs at distance 1:', sorted({tuple(sorted((i, j))) for i in range(13) for j in range(13) if i < j and abs(D[i, j] - 1) < 1e-9}) == sorted({tuple(sorted((i, (i + 6) % 13))) for i in range(13)}))
cr = lambda u, w: u.real * w.imag - u.imag * w.real
print('max distance', D.max(), ' convex (all turns same sign):', len({np.sign(cr(P[(k+1)%13]-P[k], P[(k+2)%13]-P[(k+1)%13])) for k in range(13)}) == 1)
# chains increasing
ok = all(all(D[y, (y+k) % 13] < D[y, (y+k+1) % 13] for k in range(1, 6)) for y in range(13))
print('chains increase:', ok)
# side j = 2 sin(gamma_{j+7}/2): gamma at vertex y is g[t] with y = 7t
gam = {(7 * t) % 13: g[t] for t in range(13)}
print('side formula:', max(abs(D[j, (j+1) % 13] - 2*np.sin(gam[(j+7) % 13]/2)) for j in range(13)))
