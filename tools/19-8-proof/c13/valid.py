import numpy as np
def valid(P, tol=1e-9):
    """P[0..12] complex: strictly convex in this cyclic order (turning total 2pi), all
    distances <= 1, distance 1 exactly on the pairs {y, y+6}."""
    E = np.array([P[(k + 1) % 13] - P[k] for k in range(13)])
    if np.min(np.abs(E)) < 1e-9: return False
    turns = np.angle(E[np.r_[1:13, 0]] / E)
    if not (np.all(turns > tol) or np.all(turns < -tol)): return False
    if abs(abs(turns.sum()) - 2 * np.pi) > 1e-6: return False
    D = np.abs(P[:, None] - P[None, :])
    for i in range(13):
        for j in range(i + 1, 13):
            diam = (j - i) % 13 in (6, 7)
            if diam and abs(D[i, j] - 1) > 1e-9: return False
            if not diam and D[i, j] > 1 - tol: return False
    return True
