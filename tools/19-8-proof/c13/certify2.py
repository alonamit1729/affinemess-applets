"""Certify a word: no non-regular solution with at most 8 distinct distances.

  1. near the regular 13-gon: certify13.near_regular (eps = 1e-3, else 1e-4);
  2. branch and bound over the letter domain with the tests of certify13.box_test;
  3. a box that is small (width < GUESS_W) and not discarded is tested against a nearby exact
     corner: letter values rounded to fractions of pi (denominator <= 60), checked exactly
     (angle sum, closure = 0 in Z[zeta_M]) and by corners.corner_cone with the largest eps in
     EPS_LIST that works.  Verified corner boxes x* + [-eps, eps]^(k-1) are excluded.
  4. boxes still not discarded at width MIN_W are reported.
"""
import sys, json, time, math
from fractions import Fraction
from certify13 import word_setup, near_regular, box_test, PI
from corners import corner_cone, exact_data, corner_x
from face import face_cone, face_exact, null_face_cone
from tangent import tangent_wedge
from certify13 import evaluate, ball
from flint import arb

GUESS_W = 2e-5
MIN_W = 1e-7
EPS_LIST = (1e-3, 1e-4, 1e-5, 1e-6)
BOX_BUDGET = 400000
PIF = math.pi


def letters_of(w, x):
    L = sorted(set(w))
    cnt = [w.count(l) for l in L]
    vals = [PIF / 13 + xi for xi in x]
    vals.append((PIF - sum(c * v for c, v in zip(cnt, vals))) / cnt[-1])
    return vals, cnt


def null_faces(w, k, M):
    """Faces letter_l = c0*pi (c0 = 0, 1/3) on which the closure vanishes identically (exact
    trig-polynomial identity, face.face_exact).  Returns (l, c0, j) with j a coordinate along
    which letter_l moves (M_l[j] != 0)."""
    out = []
    if k != 3:
        return out
    L = sorted(set(w))
    for l in range(3):
        t0 = w.index(L[l])
        row = M[t0]
        for c0 in (Fraction(0), Fraction(1, 3)):
            try:
                _, _, _, zero, _ = face_exact(w, l, c0)
            except AssertionError:
                continue
            if zero:
                j = next(jj for jj in range(k - 1) if not arb(row[jj]).contains(0))
                out.append((l, c0, j, row))
    return out


def nullface_test(k, M, C, bx, nf):
    """Z vanishes on the face letter_l = c0 pi.  For x in bx with s = letter_l(x) - c0 pi != 0,
    x_F = x - (s / M_l[j]) e_j is on the face, so Z(x) = (s / M_l[j]) dZ/dx_j(xi), xi on [x_F, x],
    componentwise.  If 0 is not in Re or Im of dZ/dx_j over the hull H of bx and its projection,
    no x in bx with s != 0 closes (s = 0 is not a valid configuration)."""
    l, c0, j, row = nf
    X = [ball(a, b) for a, b in bx]
    lam = PI / 13 + sum((arb(row[m]) * X[m] for m in range(k - 1)), arb(0))
    s = lam - arb(c0.numerator) * PI / c0.denominator
    xj_proj = X[j] - s / arb(row[j])
    lo = min(float(X[j].lower()), float(xj_proj.lower()))
    hi = max(float(X[j].upper()), float(xj_proj.upper()))
    if not (math.isfinite(lo) and math.isfinite(hi)):
        return False
    H = list(X)
    H[j] = ball(lo, hi)
    dz = evaluate(k, M, C, H, grad=True)['dZ'][j]
    return (not dz.real.contains(0)) or (not dz.imag.contains(0))


def guess_corner(w, x):
    vals, cnt = letters_of(w, x)
    q = [Fraction(v / PIF).limit_denominator(60) for v in vals[:-1]]
    last = (1 - sum(c * f for c, f in zip(cnt, q))) / cnt[-1]
    q.append(last)
    if max(abs(float(f) * PIF - v) for f, v in zip(q, vals)) > 1e-3:
        return None
    if any(f < 0 or f > Fraction(1, 3) for f in q):
        return None
    return q


def contained(bx, xs, eps):
    """bx inside xs + [-eps, eps]^(k-1), with a margin of 1e-12 for the float rounding of the corner
    position (exact corners differ from their float values by ~1e-16; eps >= 1e-6)."""
    e = eps - 1e-12
    return e > 0 and all(xc - e <= a and b <= xc + e for (a, b), xc in zip(bx, xs))


def certify(w):
    k, M, C = word_setup(w)
    eps_r = None
    for e in (1e-3, 1e-4):
        ok, info = near_regular(k, M, C, e)
        if ok:
            eps_r = e
            break
    if eps_r is None:
        return {'near': str(info)[:200]}
    # widened by 1e-12 so that the float box contains the closed letter domain (referee, 20 Nov 2026)
    lo, hi = -PIF / 13 - 1e-12, PIF / 3 - PIF / 13 + 1e-12
    stack = [[(lo, hi)] * (k - 1)]
    stats, left, corners, tried = {}, [], [], set()
    nfs = null_faces(w, k, M)
    nbox = 0
    while stack:
        bx = stack.pop()
        nbox += 1
        if nbox > BOX_BUDGET:
            return {'timeout': nbox, 'stats': stats, 'corners': corners, 'nleft': -1,
                    'left': [bx]}
        if all(-eps_r <= a and b <= eps_r for a, b in bx):
            stats['near'] = stats.get('near', 0) + 1
            continue
        if any(contained(bx, c['x'], c['eps']) for c in corners):
            stats['corner'] = stats.get('corner', 0) + 1
            continue
        r = box_test(k, M, C, bx)
        if not r:
            for nf in nfs:
                if nullface_test(k, M, C, bx, nf):
                    r = 'nullface'
                    break
        if r:
            stats[r] = stats.get(r, 0) + 1
            continue
        widths = [b - a for a, b in bx]
        if max(widths) < GUESS_W:
            xc = [(a + b) / 2 for a, b in bx]
            q = guess_corner(w, xc)
            if q is not None and tuple(q) not in tried:
                tried.add(tuple(q))
                xs = [PIF * float(f) for f in corner_x(w, q)]
                for eps in EPS_LIST:
                    ok, info = corner_cone(w, q, eps)
                    if not ok and k == 3 and 'cones' in str(info):
                        # thin wedges around face directions (tangent.tangent_wedge), then retry
                        wedges = []
                        for l in range(3):
                            if q[l] == 0:
                                okw, iw = tangent_wedge(w, q, l, eps, delta=1e-3)
                                if okw:
                                    wedges += [([Fraction(x) for x in d['uf']], d['j'], d['delta']) for d in iw]
                        if wedges:
                            ok, info = corner_cone(w, q, eps, wedges=wedges)
                            if ok:
                                info = {'cone': info, 'wedges': [[str(x) for x in u] + [j_, d_] for u, j_, d_ in wedges]}
                    if ok:
                        corners.append({'q': [str(f) for f in q], 'x': xs, 'eps': eps,
                                        'info': info})
                        break
                else:
                    corners.append({'q': [str(f) for f in q], 'x': xs, 'eps': 0,
                                    'failed': str(info)[:160]})
                if any(contained(bx, c['x'], c['eps']) for c in corners if c['eps']):
                    stats['corner'] = stats.get('corner', 0) + 1
                    continue
            # irrational corner on a face (one letter at 0 or pi/3): face.face_cone
            if k == 3:
                vals, _ = letters_of(w, xc)
                for l0 in range(3):
                    for c0, target in ((0, 0.0), (Fraction(1, 3), PIF / 3)):
                        if abs(vals[l0] - target) > 1e-4:
                            continue
                        lf = [l for l in range(3) if l != l0][0]
                        key = ('face', l0, str(c0), round(vals[lf], 5))
                        if key in tried:
                            continue
                        tried.add(key)
                        is_null = any(nf[0] == l0 and nf[1] == c0 for nf in nfs)
                        for eps in EPS_LIST:
                            if is_null:
                                ok, info = null_face_cone(w, l0, c0, vals[lf], eps)
                            else:
                                ok, info = face_cone(w, l0, c0, vals[lf], eps)
                            if ok:
                                corners.append({'face': [l0, str(c0)], 'null': is_null, 'x': info['x'],
                                                'eps': info['eps_eff'], 'y': info['y'],
                                                'info': info['stats']})
                                break
                        else:
                            corners.append({'face': [l0, str(c0)], 'x': xc, 'eps': 0,
                                            'failed': str(info)[:160]})
                if any(contained(bx, c['x'], c['eps']) for c in corners if c['eps']):
                    stats['corner'] = stats.get('corner', 0) + 1
                    continue
        if max(widths) < MIN_W:
            left.append(bx)
            continue
        l = widths.index(max(widths))
        a, b = bx[l]
        m = (a + b) / 2
        for cut in (-eps_r, eps_r):
            if a < cut < b and (b - a) > 4 * eps_r:
                m = cut
        stack.append(bx[:l] + [(a, m)] + bx[l + 1:])
        stack.append(bx[:l] + [(m, b)] + bx[l + 1:])
    return {'eps_r': eps_r, 'stats': stats, 'corners': corners, 'nleft': len(left),
            'nullfaces': [[nf[0], str(nf[1])] for nf in nfs],
            'left': left[:4]}


if __name__ == '__main__':
    words = json.load(open('words13.json'))
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    step = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    out = open(sys.argv[4] if len(sys.argv) > 4 else f'c2_{lo}_{hi}.jsonl', 'a')
    done = set()
    try:
        for l in open(out.name):
            done.add(json.loads(l)['i'])
    except Exception:
        pass
    for i in range(lo, min(hi, len(words)), step):
        w = words[i]
        if len(set(w)) == 1 or i in done:
            continue
        t = time.time()
        r = certify(w)
        r.update({'i': i, 'w': w, 'sec': round(time.time() - t, 1)})
        out.write(json.dumps(r) + '\n'); out.flush()
