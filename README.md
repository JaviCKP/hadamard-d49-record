# New Lower Bound for the Hadamard Maximal Determinant Problem at Order 49

A 49 × 49 sign matrix (`+1` / `-1`) with exact absolute determinant

```text
|det(M)| = 105 * 12^23 * 2^48
         = 195,793,265,632,518,893,650,964,807,625,608,936,816,640
```

This improves the previous published lower bound on [`leapsinbounds.org/constants/hadamard-maxdet-49/`](https://leapsinbounds.org/constants/hadamard-maxdet-49/) (`102 * 12^23 * 2^48`, found on 2026-12-27) by **+2.941176%** (exact factor **35/34**), raising the ratio to the 2011 Brent–Orrick–Osborn–Zimmermann upper bound (`114 * 12^23 * 2^48`) from **89.47%** to **92.11%** and closing **25% of the remaining gap**.

---

## Verify in 1 Second (Zero Dependencies)

Requires only standard Python 3 (no NumPy, no external packages; uses exact fraction-free integer Bareiss elimination):

```bash
python verify_d49.py
```

The official `leaps-in-bounds` witness file (verified and merged in [daniel-munro/leaps-in-bounds#991](https://github.com/daniel-munro/leaps-in-bounds/pull/991)) is in:
`certificates/hadamard-maxdet/hadamard-maxdet-49-lower-105x12pow23x2pow48.yml`

![D(49) verified world record](d49_record_visual.png)

---

## Exact 3-Line Algebraic Construction (Separate 105 Witness)

The certificate matrix in this repository was discovered via warm-started iterated local search (compiled x64 C# Sherman–Morrison tabu + exact 4×4 Laplace submatrix ruin-and-recreate), eliminating all off-diagonal Gram entries of magnitude 9 on both sides (`max |M M^T| = 7`, `max |M^T M| = 5`). Separately, post-hoc auditing revealed a clean deterministic 2-step construction from the 2026-12-27 order-49 witness (`102 * 12^23 * 2^48`) that produces another witness hitting the exact same `105 * 12^23 * 2^48` determinant:

1. Select rows `R = (42, 43, 44, 48)` (0-indexed). Across all 49 columns, the columnwise product of these four rows is identically `-1`.
2. Replace those four rows simultaneously with `Q * M[R, :]`, where `Q` is the orthogonal matrix:
   ```text
           [  1   1  -1  -1 ]
   Q = 1/2 [ -1   1   1  -1 ]
           [  1  -1   1  -1 ]
           [  1   1   1   1 ]
   ```
   Because every row of `2Q` has product `+1` and every source column has product `-1`, every output entry stays strictly in `{-1, +1}`, and orthogonality (`Q^T Q = I_4`) preserves `|det(M)|` identically.
3. Flip the single corner entry `(48, 48)` from `+1` to `-1`. This multiplies `|det(M)|` by exactly `35/34`, yielding `105 * 12^23 * 2^48` and eliminating all magnitude-9 Gram entries (`max |M M^T| = 5`, `max |M^T M| = 7`).

---

## Historical Progression of D(49) (in units of `12^23 * 2^48`)

- **1987** (Farmakis & Kounias): `93`
- **2003** (Orrick & Solomon): `96`
- **2026-12-27** (Finley Heederik): `102`
- **2026-12-28** (This repository): **`105`**
- **2011 theoretical upper bound** (Brent, Orrick, Osborn & Zimmermann): `114`

---

## Scope & Transparency

This result establishes a strictly improved **lower bound** (an explicit 49 × 49 witness matrix) for `D(49)`. It does **not** prove global optimality of `105 * 12^23 * 2^48` or solve the general Hadamard maximal determinant problem.
