# Conventions (W2, linear T0/T1)

## Non-dimensional model (plan v3 section 4.1)

L = 1, x = xi. Section `a(xi) = h/h0 = 1-(1-r) xi`, `e(xi) = a^3`, load `q(xi) = 1 + a_load xi`.
Parameters `mu = (r, phi_hat, k_hat, a_load)`. Energy

    Pi = int [ e th'^2/2 + a/(2 phi) (w' - th)^2 + k w^2/2 - q w ] dxi

Signs: w and q positive **downward** (towards the foundation); `M = -e th'`; `V = (a/phi)(w' - th)`;
`gamma = w' - th`, so `th` is the bending slope.

## Discretisation

- DOF vector `P = [P_w (n_w); P_theta (n_t)]`, w on degree p, theta on degree p-1 (`'mixed'`) with the
  same breaks (open knot vectors, simple interior knots). `'equal'` (theta degree p) only for the locking counter-example.
- Fixed set T1: `P_w,1`, `P_theta,1` (clamped at xi = 0), `P_w,n` (pinned at xi = 1). `T` is the selection matrix,
  `free_idx1` is 1-based.
- Breaks: `end_graded` (h0 = 1e-3, growth 1.5, layer end 0.11, 20 uniform middle elements = 40 elements).
- Fine grid `x_fine`: 1001 uniform points plus 200 log-spaced points in [1e-6, 0.05] at each end (about 1400 points;
  v3 said 1001, enlarged to resolve the boundary layers).

## Relation to cane (`src/cane/isogeometricBeamAnalysis`, read-only)

- cane DOF per control point: `[u_x u_y beta]`, equal order. `canebase.cane_solve` puts the same non-dimensional problem
  into cane's stiffness (`EYoung = I = A = alpha = 1`, `GShear = 1/phi`, L = 1) and builds its own load vector in the +y direction.
- With a +y load: `u_y = w` and `beta = +theta` (checked: cantilever tip w = 1/8 + phi/2 and beta = +1/6 to 1e-12).
  (cane's own example uses `pLoad < 0` along its normal, which gives `u_y < 0` and `beta < 0`; the tip comparison there uses abs/sign of the reference.)
- cane gotchas: `knotRefineUniformlyBSplineCurve(n)` gives n elements; `int.ngaussLoad` (field read) vs `noGPLoad` (field set by example).

## Files

MAT v7, double only, indices end with `_idx1` (1-based), `meta` is a JSON string with `schema_version`, `generator`, `created`,
`params_sha` (SHA-256 of the bytes of `params.json`), `p`, `nel`, `ng`, `case`, `formulation`.

## Solver source (added 2026-11-23)

The MATLAB full-order solver (T1 and T2, all datasets, references, check data) assembles element by element, adapted from `solveStraightTimoshenkoBeam.m` of afem-lab-main (cane basis functions, B-matrices Bk, Bg, Gauss-point loop, `K(loc,loc) += Ke*w`); see `timo.elemGrid`, `timo.assembleElem`. DOF layout is [P_w; P_theta]. The earlier global-operator assembly remains available with the environment variable `AFEM_SOLVER=legacy` for cross-checks only.
