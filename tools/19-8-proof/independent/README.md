# Independent checks for g(8) = 19 (Claude, 20 November 2026)

Programs written separately from the original check in `..` (endpoints.py, partA.py, thrackles.py), from
the descriptions in the paper `../paper/eight-distances.tex`, not from that code. They use Python 3,
python-flint 0.9.0 and mpmath.

| program | what it checks | result |
|---|---|---|
| `lattice14.py` | (1) all 14-point subsets of the triangular lattice with squared distances in {1,3,4,7,9,12,13}, by a clique search through the lattice points of squared length <= 13, up to translation, rotation and reflection; (2) for each, the largest set with at most 8 distances containing it. Candidates come from the propagation lemma (every added point lies in Q(sqrt -3)): circumcentres, and points of (1/3)Z[w] with integer squared distances to >= 12 anchors (dual-lattice argument; the difference lattice of every 12 of the 14 points is Z[w]). | 81 sets, the same 81 as `fourteen/result.json`; 77 reach 19 points and 4 reach 18; candidate counts and maxima agree with `partA.py` set by set. |
| `all19.py` | every compatible set of 5 candidates for the 77 sets that reach 19 | 78 completions, all congruent to the hexagon H_2 |
| `polygons14.py` | R14, R15 minus a vertex, R13 plus centre (budget 1), R13 (budget 2), R15 (budget 1): points on the symmetry axes (the only possible candidates besides the centre), 60-digit arithmetic | same candidates and maxima as `partA.py` and `circles_check.py` (15, 16, 14; 14, 16) |
| `graphs.py` | sets of pairwise meeting chords of a convex m-gon covering all vertices with no cover by 6 vertices, up to dihedral symmetry | 0 for m <= 12, 1 (C13) for m = 13, 106 for m = 14, 783 for m = 15; the lists equal `graphs14.json`, `graphs15.json`; the totals of covering chord sets agree with `thrackles.py` for every m |
| `ranksearch.py` | the rank search with rules (B), (S), (G) of Section 6 of the paper (own propagation of (B) by a forward-backward pass, (S) also propagated with three ranks known, (G) with exact FLINT factorisation and rational row reduction, degree-4 lift at leaves) on all 783 graphs with m = 15 and all 106 with m = 14, including the graphs with a 13-cycle and the 15-cycle | see `rank15_*.jsonl`, `rank14_*.jsonl`: no surviving leaf; circle leaves only with all m endpoints on one circle, on exactly the same graphs as the original search |
| `test_rank.py` | sanity: the true ranks of the regular 14- and 15-gons pass (B), (S), (G) and end as circle leaves; the planarity polynomials vanish on all 3876 quadruples of H_2; `feasible_signs` agrees with brute force on 20,000 random inputs (checked separately) | passes |

Not reimplemented: the 13-cycle certificate (`../c13/`), which was re-run from the archived code with
identical per-word results, and `fourteen.py`.
