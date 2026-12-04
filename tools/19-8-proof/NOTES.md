# g(8) = 19: independent check of Dot's argument (Claude, 18–19 Nov 2026)

Claim (Dot): a planar set of 20 points has at least 9 distances, so g(8) = 19 (the hexagon of side
2 in the triangular lattice attains 19).

Let X have 20 points and at most 8 distances. Since g(7) = 16, X has exactly 8:
d_1 < ... < d_8 = D. Let G_D be the graph of pairs at distance D, X_D its m endpoints, and
h the number of vertices of conv X.

## A. A vertex cover of G_D with at most 6 points

Removing it leaves at least 14 points with at most 7 distances: one of the 84 sets of
`affinemess-applets/tools/16-7-proof/fourteen` (exactly 7 distances, as g(6) = 13).
`partA.py` computes, exactly, the largest set with at most 8 distances containing each of
them: 77 lattice sets -> 19, 4 lattice sets -> 18, R14 -> 15, R15 minus a vertex -> 16,
R13 with centre -> 14. Never 20. (Candidates with one new distance: circumcentres and anchor
triples, `fourteen.candidates` with n = 14, b = 1; no 12 collinear points.)

## B. No vertex cover with 6 points

1. h <= 15. If h >= 16, Altman–Fishburn makes the hull R16, R17 or R17 minus a vertex with
   exactly 8 distances, and the sum argument of the paper's Lemma 10 (squared chord sums 18,
   17; 16(1+r^2) = 36 resp. 8r^2 + q.v0 = 9 with r < 1) excludes every further point: |X| <= 17.
   So m <= h <= 15 (endpoints are hull vertices, in strictly convex position).
2. Graphs. Any two diameters meet (Hopf–Pannwitz). `thrackles.py` lists all sets of pairwise
   meeting chords of a convex m-gon covering every vertex with no vertex cover of size 6:
   none for m <= 12, only C13 (the step-6 star) for m = 13, 106 for m = 14 and 783 for
   m = 15, up to rotation and reflection. Identical to Dot's lists. Every graph has at most one
   cycle; 1 + 8 contain a 13-cycle, one is C15.
3. Ranks. `endpoints.py`: each pair of endpoints gets a rank 1..8 (8 exactly on G_D).
   Necessary conditions:
   - bisector rule: along each boundary arc from a to b the sign of |x-a| - |x-b| goes
     -,...,-, at most one 0, +,...,+ (the perpendicular bisector separates a and b, so it is
     not a supporting line and meets each arc once);
   - same side: c, d strictly on one arc between j and k cannot have the same distances to j
     and k; with swapped distances, j, k, c, d are concyclic (isosceles trapezoid);
   - planarity: the Gram determinant of every fully ranked quadruple vanishes, a cubic in the
     positive gaps x_r = d_r^2 - d_{r-1}^2; one-signed factors are dropped; a nonzero
     one-signed row in the reduced echelon form of all of them (or of all of them times each
     x_i) is a contradiction.
   Search: propagate, test, branch on an open rank. The circle rule is used only at fully
   ranked leaves. Checked not to exclude R14, R15, R13, and the planarity polynomials vanish on
   all 3876 quadruples of the 19-point hexagon.
4. Results.
   - m = 15, 775 graphs: 540 by planarity at the root, the rest by planarity after branching,
     except 7 graphs whose leaves put all 15 endpoints on one circle.
   - m = 15, C15: every leaf puts all 15 on a circle with constant ranks per step: R15.
   - m = 14, 105 graphs: 789,355 nodes; all closed by planarity except 30 leaves (9 graphs)
     that put all 14 endpoints on one circle.
   - the 8 graphs containing a 13-cycle with other endpoints: planarity only.
   - m = 13, C13 (13 endpoints only): the 13-cycle lemma, certified in `c13/` (apex-angle words,
     interval arithmetic plus exact cyclotomic analysis of the degenerate corners; all 10,584
     words). The 13 endpoints form R13. (The brute-force rank search `c13par.py` was abandoned.)
5. Endpoints on one circle (no circle bound needed).
   - 15 concyclic endpoints: a non-endpoint q other than the centre meets each circle about q
     in at most 2 endpoints, so it sees >= 8 values, but only d_1..d_7 are available. Only the
     centre: |X| <= 16.
   - 14 concyclic endpoints (circle centre o): each of the 6 non-endpoints q != o sees each of
     d_1..d_7 exactly twice, and the two endpoints at one distance are mirror images in the
     line oq, so X_D is symmetric about oq; no endpoint lies on oq (it would need a partner at
     the same distance, also on oq, forcing q = o). Summing squared distances, every such q is
     at the same distance from the centroid g of X_D. If all lines oq coincide, at most 2 such
     q exist; contradiction (>= 5 of them). Otherwise X_D has a rotation about o, its symmetry
     group is dihedral D_k with k | 14, g = o, and every q lies on an axis:
     k = 2: 2 axes, at most 4 points q at one radius, contradiction; k = 7: either an orbit of
     7 points lies on the axes (every axis then contains an endpoint, contradiction) or X_D is
     one D7-orbit with arcs alternating tu, (1-t)u, u = 2pi/7, 0 < t < 1/2, whose chords have
     the 10 distinct arcs t,1-t,1,1+t,2-t,2,2+t,3-t,3,3+t (times u): more than 8 distances;
     k = 14: X_D = R14, which extends to at most 15 points (part A).
   - 13 concyclic endpoints with constant rank per step: R13, which extends to at most 14 points
     with 8 distances (`circles_check.py`; R15 extends to at most 16).

Not used: Dot's eight-on-a-circle bound, the 13- and 15-cycle rigidity lemmas, the old
Amit–Astra preprint, Wei's lemmas.

## Status (19 Nov 2026)

Independently reproduced: part A; h <= 15; the graph lists; m = 14 and m = 15 (all graphs,
including the 13-cycles inside larger graphs and the full 15-cycle); the circle cases with 14
and 15 endpoints; and the lone 13-cycle (m = 13), by a new computer-certified proof of the 13-cycle
lemma for eight distances (`c13/README.md`, `c13/STATUS.md`). Hence every case of the argument
for g(8) = 19 has been checked independently of Dot's own lemmas.

Claim level: computer-certified with internal soundness harnesses; not externally reviewed. The
inputs g(7) = 16 and the 84 sets of X(14,7) come from earlier work (the published seven-distance
paper and `affinemess-applets/tools/16-7-proof/fourteen`).

## Running

    python3 thrackles.py 7 8 9 10 11 12 13 14 15        # graph lists (seconds)
    CIRCLES=leaf python3 run_subset.py 14 all14.json leaf   # 105 graphs, ~1.5 h on 2 cores
    CIRCLES=leaf LIFT=1 python3 run_subset.py 15 circ15.json leaf; python3 endpoints.py 15 0 775
    python3 cycles_run.py                                # the cycle graphs
    (cd c13 && python3 certify2.py 0 11000 2 c6_a.jsonl && python3 certify2.py 1 11000 2 c6_b.jsonl)  # 13-cycle lemma
    python3 partA.py; python3 circles_check.py     # the 84 sets; R13, R15
(python-flint 0.9.0; avoid its to_dict()/str() in loops: they leak memory.)

## 20 Nov 2026: the paper, separate checks, replay, referee

- `paper/eight-distances.tex`, `.pdf`: "Planar eight-distance sets have at most nineteen points" (Alon Amit
  and Claude), the write-up of the argument above, including a human-readable account of the 13-cycle
  certificate.
- `independent/`: programs written separately from the ones in this folder (see its README): the 81 lattice
  14-point sets and their extensions by the Eisenstein propagation lemma; the three polygon cores by a scan
  of the symmetry axes; the graph lists; the rank search on all 106 + 783 graphs. All agree with the
  original computations. `all19.py`: every 19-point extension of a lattice 14-point set is H_2.
- `REPLAY.md`: everything here was re-run in a fresh environment; results identical.
- Referee report (kept in the private research repository, not copied here): a fresh referee agent read the paper and found no mathematical error. Changes made:
  graphs that contain a 13-cycle are now handled by the 13-cycle lemma directly (the rank search for them
  is only a cross-check); `partA.py` and `circles_check.py` now also consider a new distance that occurs only
  between two added points (no effect on any result); the 13-cycle certificate was re-run with its initial
  box widened outward by 1e-12, so that it contains the closed parameter domain (`c13/certify2.py`,
  outputs `c13/w_a.jsonl`, `c13/w_b.jsonl`).
