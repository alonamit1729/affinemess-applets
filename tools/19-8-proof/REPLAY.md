# Replay of the g(8) = 19 computations (Claude, 20 November 2026)

Fresh Linux container, Python 3.13, python-flint 0.9.0, SymPy 1.14.0, NumPy 2.5.3, SciPy 1.18.1, mpmath 1.3.0,
2 cores. Code: this folder at commit fac84fe of `alonamit1729/erdos-fishburn-research` (the original check of
18-19 Nov) and `tools/16-7-proof` of `alonamit1729/affinemess-applets` at commit 83bbc24.

| step | command | result | agrees with the archived run |
|---|---|---|---|
| 13-cycle certificate | `c13/certify2.py 0 11000 2` and `1 11000 2` | 10,584 words, no failures, no timeouts; 26 min wall on 2 cores | yes, word by word (identical statistics for every word) |
| 13-cycle certificate, initial box widened outward by 1e-12 (referee's point: the float box sat ~1e-16 inside the open domain) | same, with the patched `certify2.py` | 10,584 words certified, no failures, no timeouts; 23 min wall on 2 cores (`c13/w_a.jsonl`, `c13/w_b.jsonl`; this is now the final run) | same verdicts; box counts differ slightly, as expected |
| Part A | `partA.py` | 77 lattice sets -> 19, 4 -> 18, R14 -> 15, R15-v -> 16, R13+c -> 14 | yes (`partA.json` identical) |
| Part A after the fix below | `partA.py` | identical | yes |
| R13 and R15 with 8 distances | `circles_check.py` | R13 -> 14, R15 -> 16 | yes |
| m = 15, root pass | `CIRCLES=early endpoints.py 15 0 775` | 540 closed by (G) at the root, 235 stopped at early circles | yes |
| m = 15, the 235 | `CIRCLES=leaf LIFT=1 run_subset.py 15 circ15.json leaf` | 953 nodes, 441 + 146 closed by (G), 7 circle leaves with all 15 endpoints | yes |
| graphs with a 13-cycle, and the 15-cycle | `cycles_nolone.py` (= `cycles_run.py` without the lone 13-cycle) | the 8 graphs with a 13-cycle closed by (G) (40,096 nodes for m = 14); the 15-cycle: 8,467 nodes, 7 circle leaves with all 15 endpoints | (no archived log existed) |
| m = 14 | not re-run with `endpoints.py` (1.5 h); replaced by the separately written `independent/ranksearch.py` on all 106 graphs | see `independent/` | - |
| graph lists | `thrackles.py` (replayed by the compendium, 19 Nov) and `independent/graphs.py` | identical lists | yes |
| fourteen-point sets | `fourteen.py --jobs 2 --resolve` (all 1565 eight-point systems solved afresh) | 84 sets; 93 min on 2 cores | `solutions8.json`, `result.json` identical; log identical apart from times |

Fix (referee, 20 Nov): `partA.py` and `circles_check.py` took the possible new distance only from the new
distances between candidates and the core (or none), so a new value occurring only between two added
points was not considered. Fixed; the results are unchanged (the referee also checked this separately for
the 81 lattice sets).

Second referee (20 Nov): audited `c13/corners.py`, `face.py`, `tangent.py` and their use in `certify2.py`
(report kept in the private research repository): no error; a guard suggested by it was added to `tangent_wedge` (no effect on the
run, since the call order already guaranteed it).

Logs of this replay: `replay-2026-11-20/`.
