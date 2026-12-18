# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this project is

A MATLAB testbed for **eigenvector deflation with inhomogeneous boundary conditions**, as a model for deflation
in the WaveHoltz solver of cgWave (`../cgwave`, see cgwhDoc Section 6.6). It solves

    Delta u - alpha^2 u = f,   u = g on the boundary          (alpha=0: Poisson)

in 1D on [0,1] or 2D on the unit square, at second or fourth order, with damped Jacobi (the analogue of the
WaveHoltz fixed-point iteration), GMRES, or augmented GMRES. The boundary and ghost points are kept as unknowns,
as in cgWave: each iteration updates the interior points and then applies the boundary conditions, so one
iteration is an affine map `v <- S v + b`.

The plan and all results are in `doc/deflationTests.tex` (build with `pdflatex` in `doc/`). Keep that document
up to date: add results there, and refresh its tables when a change alters documented numbers.

## Running

MATLAB is at `/Applications/MATLAB_R2023b.app/bin/matlab` (not on the PATH); run non-interactively with
`matlab -batch "..."` from this directory. Use function syntax when an option contains commas
(command syntax splits on commas):

```matlab
deflate                                   % usage
deflate -N=20 -numDeflate=4               % 1D, order 2, Jacobi, default list of methods
deflate('-nd=2','-N=20','-order=4','-bcApproach=cbc','-problem=gZeroFBoundary','-methods=none,devd,devdLeft,devdLift,elim')
deflate('-N=100','-numDeflate=6','-solver=gmres','-methods=none,devdLeft,agmres')
deflate('-order=4','-bcApproach=extrap','-alpha=20','-lift=poisson','-liftShift=200','-methods=devdLeft,devdLift')
```

`deflate` prints a table (iterations, rate, error against the direct solution `Uref`, error against the exact
solution, error in the deflation coefficients) and returns `outPar.results`. Plots: `-plotOption=1`,
`-savePlots=1` (to `fig/`), `-xMax=` to zoom the residual plot, `-plotSuffix=` for the file name.

Residuals are normalized by the right-hand side of the undeflated problem, so all methods are on the same scale.
For the fixed-point iteration the residual is the change in the iterate after any deflation of the iterate,
`||v_{k+1}-v_k||` (as in cgWave); measuring `||Pi(v)-v||` before the deflation makes `devdIt` look stalled.

## Regression tests

```matlab
runChecks              % compare with check/*.check (30 cases, about 8 s)
runChecks -replace=1   % save new check files after a deliberate change or a new case
```

Run `runChecks` after every change. Cases are listed in `runChecks.m`, one per documented finding.

## Code layout

- `deflate.m` — parameters (`par`), command-line options, setup, summary table, plots.
- `src/setupGrid.m` — 1D/2D grid, linear index `grid.idx(i[,j])`, index sets `iI` (interior), `ib` (boundary),
  `ig` (ghost), `iB` (boundary+ghost), inner-product weight.
- `src/defineProblem.m` — test problems (`trig`, `gaussian`, `gZeroFBoundary`) as functions of `(x,y)`:
  `ue`, `f`, `lapf` (Laplacian of f), `g`, and the CBC data `cbc1`, `cbc2`.
- `src/buildOperator.m` — the full matrix `A` with interior, Dirichlet and ghost rows (`op.rowType`:
  1=Dirichlet, 2=CBC1, 3=CBC2, 4=extrapolation; `op.bpt` = boundary point of each condition), the blocks
  `A_II, A_IB, A_BI, A_BB` (`op.ABBfac` is a factorization), and the eliminated system `Ar`, `fEff`.
- `src/getEigenvectors.m` — right eigenvectors of `Ar` (orthonormalized within clusters of equal eigenvalues),
  biorthogonal left eigenvectors (`inv(V)'`), extension to boundary/ghost points; approximate types
  (`continuous`, `coarse` (1D)); completes clusters when choosing `numDeflate`.
- `src/solveMethod.m` — one deflation method: coefficients, lift, deflated forcing, iteration, inflation;
  also the lifts (`compatibleLift`, `poissonLift`, `gammaLift`).
- `src/gammaFunction.m` — gamma(x) for the gamma lift; `src/gammaDefiniteness.m` — definiteness of Delta_h + gamma for Helmholtz;
  `src/gammaLiftHelmholtz.m` — gamma lift for Helmholtz (indefinite lifts, partial solves, dropping bad modes).
  `src/localLiftHelmholtz.m` — local lifts (gamma or Helmholtz solved in a layer next to the boundaries with data).
- Problems also include `oneSide` (data and forcing essentially only near x=xa).
- Helmholtz: `-omega=` gives Delta u + omega^2 u = f (the coefficient used everywhere is `alpha^2 - omega^2`). The Jacobi/GMRES
  solvers in `deflate` are not meant for the indefinite problem; use direct solves (as in `gammaLiftHelmholtz`) until Phase 4.
- `src/fixedPoint.m`, `src/augmentedGmres.m` — iterations (GMRES = AGMRES with no augmented vectors).
- `src/plotResults.m`, `src/writeCheckFile.m`, `src/assignDefaults.m`.
- `matlabUtilities/` — `assignCommandLineOption` etc., copied from `../incompressibleNavierStokes`.

## Methods (`-methods=`)

`none`, `devd` (Algorithm 2 of the deflation paper), `devdIt` (also deflate the iterate), `devdFlux`
(continuous boundary-flux term, 1D only), `devdLeft` (extended left eigenvectors), `devdLift` (lift with
`-lift=zero|smooth|compatible1|compatible|poisson1|poisson|gamma`, `-liftShift=s`, `-gammaDelta=`; smooth/compatible are 1D only),
`devdLiftIt` (lift and deflate the iterate), `elim` (eliminate boundary and ghost points), `agmres` (augmented GMRES), `agmresLift` (lift, then AGMRES on the remainder).

## Conventions and pitfalls

- Eigenvalues: `Ar phi = -lam2 phi`; inner product `(u,v)_h = weight * sum_I u v`; `(phi,phi)_h = 1`,
  `(psi,phi)_h = 1`. The "true" coefficients use the exact discrete left eigenvectors.
- Repeated eigenvalues (2D): eigenvectors must be orthonormalized within a cluster, and deflation sets must
  contain complete clusters (done automatically).
- In the CBC rows the alpha terms are in the data, not the matrix, so the boundary rows are the same for
  Poisson and modified Helmholtz (needed by the Poisson lifts).
- Order 4 needs damped Jacobi (`-omegaJ` < 0.94); the default is 2/3.
- In 2D the CBC rows are used only at boundary points that are not corners; ghost points near the corners
  use extrapolation.
