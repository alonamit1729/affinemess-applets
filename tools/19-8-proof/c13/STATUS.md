# Status (19 Nov 2026)

**The 13-cycle lemma is computer-certified.** Final run `c6_a.jsonl` + `c6_b.jsonl`, a single
code version (this commit), covers all 10,584 words with at least two letters, with no failures and
no timeouts. The one-letter word is the regular 13-gon. CPU time was 5,525 s (two processes).

What did the work, totalled over all words:

| exclusion | count |
|---|---|
| boxes by closure | 1,735,018 |
| boxes by count (>= 9 distances) | 239,484 |
| boxes by letter range | 114,746 |
| boxes by chain | 5,988 |
| boxes by null-face factoring | 4,065 |
| boxes inside verified corner neighbourhoods | 27,319 |
| regular-13-gon neighbourhood | 10,584 (one per word) |
| verified rational corners | 5,323 (2 of them with tangent wedges) |
| verified irrational face corners | 199 |
| verified null-face corners | 4 |

Soundness checks, all passing:

* `harness.py`: Newton solutions near the rational corners, on hand-picked cases and on a random
  sample of 14 corners from c6.
* `edgeharness.py`: about 3.4 million distinctness claims, sign-consistent.
* `nfharness.py`: 152 genuine G = 0 solutions.
* `tharness.py`: 389 wedge solutions and about 1.9 million wedge distinctness claims.

Each harness was shown to catch a planted error. `harness.py` also caught one real error during
development, since fixed.

Claim level: computer-certified, internally cross-checked; not independently reproduced, not
externally reviewed. Trusted components: python-flint 0.9.0 (arb ball arithmetic, fmpz_poly), the
model (section 1 of README.md, with `model_check.py`), and the exactness of the cyclotomic
reductions.

With this, every case of the g(8) = 19 argument in `../README.md` has been reproduced
independently of Dot's own 13-cycle lemma.

## 20 Nov 2026

* Re-run in a fresh environment (python-flint 0.9.0): identical statistics for every word.
* A referee noticed that the initial box was built from floats lying about 1e-16 inside the open domain.
  `certify2.py` now starts from a box widened outward by 1e-12. Final run with that version: `w_a.jsonl`,
  `w_b.jsonl`, all 10,584 words certified, no failures, no timeouts (about 45 CPU minutes). Totals:
  closure 1,728,791; count 238,233; letters 115,054; chain 6,018; null face 4,068; corner boxes 27,315;
  verified corners 5,325 rational (2 with tangent wedges), 199 on faces, 4 on null faces.
* A second referee audited corners.py, face.py, tangent.py and their use in certify2.py (`../referee2-2026-11-20.md`):
  no error. Added the guard it suggested in `tangent_wedge` (closure exactly 0 at the corner); in the
  pipeline this was already guaranteed by the call order, so the final run is unaffected.
