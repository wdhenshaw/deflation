# Deflation tests

MATLAB testbed for eigenvector deflation with inhomogeneous boundary conditions.
The plan is in `doc/deflationTests.tex`. Background: cgwhDoc Section 6.6.

Model problem: `Delta u - alpha^2 u = f` (Poisson for `alpha=0`), `u = g` on the boundary, in 1D or on the unit square
(`-nd=2`), solved with damped Jacobi
(the analogue of the WaveHoltz fixed-point iteration) or GMRES. The boundary and ghost points are
kept as unknowns, as in cgWave: each iteration updates the interior and then applies the boundary
conditions, so one iteration is an affine map `v <- S v + b`.

Status (Dec 17, 2026): Phases 1-3 are implemented: 1D and the 2D unit square (`-nd=2`), orders 2 and 4 (`-bcApproach=extrap|cbc`),
with approximate eigenvectors (`-eigType=continuous|coarse`), consistent deflation (`-deflateOp=1`),
lifts `-lift=zero|smooth|compatible1|compatible|poisson1|poisson|gamma` (with `-liftShift=s` for the Poisson lifts and the
interior value of gamma, and `-gammaDelta=` for the width of the gamma layer), and
the modified Helmholtz equation `u_xx - alpha^2 u = f` (`-alpha=`).

## Running

Use function syntax when an option contains commas:

```matlab
deflate -N=20 -numDeflate=4 -solver=jacobi
deflate('-N=20','-numDeflate=4','-solver=jacobi','-xMax=250','-methods=none,devd,devdFlux,devdLeft,devdLift,elim')
deflate('-N=100','-numDeflate=6','-solver=gmres','-methods=none,devd,devdLeft,elim,agmres')
deflate('-problem=gaussian','-methods=none,devd,devdIt,devdLeft,elim')
deflate('-order=4','-bcApproach=cbc','-problem=gZeroFBoundary','-methods=none,devd,devdLeft,devdLift,elim')
deflate('-eigType=coarse','-deflateOp=1','-methods=none,devd,devdLeft,devdLift,elim')
deflate('-nd=2','-N=20','-order=4','-bcApproach=cbc','-problem=gZeroFBoundary','-methods=none,devd,devdLeft,devdLift,elim')
deflate('-order=4','-bcApproach=cbc','-alpha=5','-lift=poisson','-methods=none,devdLeft,devdLift')
deflate('-order=4','-bcApproach=extrap','-alpha=20','-lift=poisson','-liftShift=200','-methods=none,devdLeft,devdLift')
```

Run `deflate` with no arguments for the list of options.

## Regression tests

```matlab
runChecks              % run all cases and compare with the check files in check/
runChecks -replace=1   % save new check files (after a deliberate change, or when adding a case)
runChecks -itsTol=1    % allow iteration counts to differ by 1 (e.g. on another machine)
```

The cases (20 in 1D, 8 in 2D, and 2 for the Helmholtz lift routines `gammaLiftHelmholtz` and `localLiftHelmholtz`) are listed in `runChecks.m` (one per documented finding in `doc/deflationTests.tex`). Each check file stores,
for every method, the iteration count, the error against the direct solution (`errRef`) and the error in the deflation
coefficients (`cErr`). Iteration counts are compared exactly; errors to a relative tolerance of 1e-2, with values
below 1e-11 (round-off) treated as equal. For the Helmholtz lift routines each line is one lift variant, storing the
GMRES iterations (0 for direct solves), `max|Ug|` (in the `errRef` field) and the coefficient error.
To add a case, add a line to the `cases` list (`{name, options}` for `deflate`, `{name, @routine, options}` for a lift routine)
and run `runChecks -replace=1`.

## Methods (`-methods=`, comma separated)

| method     | description |
|------------|-------------|
| `none`     | no deflation |
| `devd`     | direct deflation, Algorithm 2: coefficients `(f,phi)/(-lam2)`, boundary data ignored |
| `devdIt`   | `devd` and deflate the iterate after each step (line 10 of Algorithm 2) |
| `devdFlux` | Fix 1, continuous form: add the boundary term `g dphi/dn` (one-sided differences; 1D only) |
| `devdLeft` | Fix 1, exact form: extended left eigenvectors applied to the full rhs `[f_I; G]` |
| `devdLift` | Fix 2: lift the boundary data (`-lift=zero|smooth|compatible1|compatible|poisson1|poisson`) and iterate with homogeneous BCs |
| `devdLiftIt` | `devdLift` and deflate the iterate after each step (fast and truncation-accurate with a smooth lift) |
| `elim`     | eliminate the boundary and ghost points, iterate on the interior with `fEff` |
| `agmres`   | augmented GMRES with the eigenvectors as augmented vectors |
| `agmresLift` | lift the boundary data (`-lift=`) and apply augmented GMRES to the remainder |

## Files

- `deflate.m` : main program (parameters, setup, summary table, plots)
- `src/setupGrid.m`, `src/defineProblem.m`, `src/buildOperator.m` : grid, test problem, full system `A U = R`
- `src/getEigenvectors.m` : right and left eigenvectors of the reduced operator, extended to the boundary and ghost points
- `src/solveMethod.m` : one deflation method (Jacobi or GMRES)
- `src/fixedPoint.m`, `src/augmentedGmres.m` : iterations
- `src/plotResults.m` : residual histories and the spectrum of `S`
- `runChecks.m`, `src/writeCheckFile.m`, `check/` : regression tests
- `src/gammaFunction.m`, `src/gammaDefiniteness.m` : the gamma lift coefficient, and a check that the gamma-lift operator is definite for Helmholtz
- `src/gammaLiftHelmholtz.m` : the gamma lift for Helmholtz (`-omega=`), including indefinite lifts, partial solves and dropping bad modes:
  `gammaLiftHelmholtz('-nd=1','-N=200','-order=4','-bcApproach=extrap','-omega=50','-deltas=[0.25 0.5 0.7 1.0]')`
- `src/localLiftHelmholtz.m` : local lifts (gamma or Helmholtz solved in a layer next to the boundaries with data, zero outside):
  `localLiftHelmholtz('-nd=2','-N=60','-omega=20','-bcApproach=extrap','-problem=oneSide','-sides=left','-widths=[0.25 0.5 1]')`
- `matlabUtilities/` : command-line parsing and figure utilities (from incompressibleNavierStokes)
- `CLAUDE.md` : guidance for Claude Code (layout, conventions, pitfalls)
