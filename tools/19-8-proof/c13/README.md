# The 13-cycle lemma for eight distances

**Lemma.** Let p_0, ..., p_12 be in strictly convex position, with diameter graph (pairs at the
largest distance D) exactly the step-6 star {p_y, p_{y+6}}, and spanning at most 8 distinct
distances. Then they form a regular 13-gon.

This closes the case m = 13 of the g(8) = 19 argument in `../README.md`: the 13 endpoints form
R13, which extends to at most 14 points with 8 distances (`../circles_check.py`).

Claim level: computer-certified (interval arithmetic with python-flint/arb, exact arithmetic in
cyclotomic fields), with internal soundness harnesses. Not independently reproduced.

## 1. Reduction to words in apex angles

Take D = 1. Walk the star in the order y_t = 7t (mod 13). The steps v_t = p_{y_{t+1}} - p_{y_t}
are unit vectors with v_{t+1} = -e^{i g_{t+1}} v_t, where g_t is the apex angle at p_{y_t}
(the angle between its two diameters). So v_t = (-1)^t e^{i Gamma_t}, Gamma_t = g_1 + ... + g_t.
The star closes, sum_t v_t = 0, and sum_t g_t = pi (Reuleaux polygon). The side opposite p_{y_t}
has length 2 sin(g_t / 2) < 1, so 0 < g_t < pi/3. (`model_check.py` checks the model on a
constructed 13-gon.)

**Chains.** For each y, |p_y p_{y+1}| < |p_y p_{y+2}| < ... < |p_y p_{y+6}| = 1, and the same
with -k. Proof: the perpendicular bisector of the side p_{y+k} p_{y+k+1} (k = 1..5) passes
through the apex p_{y+k-6} (both endpoints are at distance 1 from it), and meets the boundary of
the convex polygon only there and at the side's midpoint. So the vertices strictly between
p_{y+k-6} and p_{y+k}, p_y among them, are strictly closer to p_{y+k}.

Hence with at most 8 distances the side lengths have rank at most 3, so at most three side
lengths occur, and the g_t take at most three values. `words.py` lists the cyclic words of length
13 over at most three letters up to rotation, reflection and renaming: 1 + 189 + 10,395 = 10,585.
For each word, the letters other than the last are pi/13 + x_l (the parameters), and the last is
fixed by the angle sum.

The lemma follows if, for every word, the only point of the parameter domain where the star closes
and the 13 points have at most 8 distinct distances is the regular 13-gon (x = 0).

## 2. The certificate (`certify2.py`)

Branch and bound over the parameter domain. A box is discarded when one of these holds
(arb balls, centred mean-value forms):

* **closure**: 0 is not in Re or Im of sum v_t;
* **letters**: some letter is <= 0 or >= pi/3 on the whole box;
* **chain**: some chain inequality fails on the whole box;
* **count**: the 78 squared distances need at least 9 distinct values (interval stabbing;
  diameters are exactly 1);
* **null face**: if the closure vanishes identically on a face {letter = 0 or pi/3} (an exact
  trig-polynomial identity), then near it Z = s * dZ/ds(xi), s the letter's offset, and the box is
  discarded if 0 is not in Re or Im of dZ/dx_j over the box and its projection onto the face.

Neighbourhoods of special points are handled by first-order (and some second-order) cone arguments:
every x != x* in x* + [-eps, eps]^2 is x* + r u with u on the boundary of the unit square, and a
function f with f(x*) = 0 satisfies f(x)/r in grad f(B).u (or the second-order analogue).

* **Regular 13-gon** (`certify13.near_regular`, eps = 1e-3 or 1e-4).
* **Rational corners** (`corners.corner_cone`): points where some letter is 0 or pi/3 and all
  letters are rational multiples of pi. The 13-gon degenerates (merged vertices, or a side of
  length 1) towards a regular Reuleaux 3-, 5-, 7-, 9- or 11-gon. Exact data in Z[zeta_M]: the
  closure is exactly 0, which squared distances are exactly equal, and exact gradients. A
  direction cone is cleared by:
  - feasibility: a letter leaves (0, pi/3);
  - closure: first order; second order along exact kernel directions; second order with a
    feasibility sign;
  - count, at least 9 certified-distinct values: first-order differences; merged pairs factored
    through the face on which they vanish (z_p = s Psi_p); second-order differences with
    feasibility signs.
  If x* is interior it must itself have at least 9 distinct distances.
* **Irrational corners on a face** (`face.face_cone`): along a face the quantities are exact trig
  polynomials in one letter y, with coefficients in Z[zeta_M]. Face identities give equal
  distances. A closure symmetry Z = zeta^m e^{i gamma y} conj(Z) makes e^{-i theta(y)} Z real, so a
  certified sign change gives an exact root. Then the same cone argument applies.
* **Corners on null faces** (`face.null_face_cone`): the same, for G = Z / s.
* **Tangent wedges** (`tangent.tangent_wedge`): where a solution curve leaves a corner tangent
  to a face (s ~ r^2), blow up with kappa = s / rho^2 in a thin wedge around the face direction.
  The closure restricts kappa, and the count uses kappa-dependent second-order differences.

A small box that is not discarded triggers a guess of a nearby corner (rational letters with
denominator <= 60, or a face point). It is verified as above, and the boxes inside the verified
neighbourhood are dropped.

## 3. Soundness checks

* `harness.py`: genuine closure solutions found by Newton near rational corners never lie in
  cones excluded by feasibility or closure. It caught a real error, an n vs i*n slip in the
  second-order closure functional, which was fixed.
* `edgeharness.py`: every pair certified distinct inside a cone keeps one sign of d_a - d_b at
  sampled feasible points (50 digits). It detects a planted sign error.
* `nfharness.py`: genuine solutions of G = 0 near null-face corners (50 digits) never lie in
  excluded cones. It detects a planted error in grad G.
* `tharness.py`: the same two checks inside tangent wedges.
* A python-flint 0.9.0 bug, `arb ** 2` returning NaN for balls with midpoint exactly 0, is
  avoided by writing x * x. Non-finite enclosures fail safe.

## 4. Results

Final run with the code at this commit: `c6_a.jsonl`, `c6_b.jsonl` (see STATUS.md).
Numerically (`explore.py`), every genuine non-regular solution has at least 14 distances, so the
margin is large.

## Running

    python3 words.py                         # words13.json
    python3 certify2.py 0 11000 2 c6_a.jsonl # even words   (about 45 min with two processes)
    python3 certify2.py 1 11000 2 c6_b.jsonl # odd words
    python3 harness.py hcases2.json; python3 edgeharness.py ecases.json
    python3 nfharness.py; python3 tharness.py

python-flint 0.9.0, numpy, scipy, mpmath.
