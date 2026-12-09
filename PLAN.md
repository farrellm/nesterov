# Nesterov — Implementation plan

The milestones of DESIGN.md §16, broken into steps. **Each step is one pull request**: it builds
with `-Werror`, passes every CI step that exists at that point, adds its `CHANGELOG.md` line, and
updates `DESIGN.md` in the same commit if it changes a decision (§2.9). Section references (§) are
to DESIGN.md. Steps are numbered `M<n>.<k>` and are in dependency order within a milestone. A step
marked *(may split)* is expected to review as two PRs; where to cut is stated.

Nothing is built yet.

## Tracks

```
M0 ─> M1 ─> M2 ─┬─> M3 ─> M4 ─> M5 ──────────────┐
                ├─> M6 (ADMM: M6.1–M6.6)         ├─> M10 ─> M12 ─> M13 ─> M14 ─> M15
                ├─> M7 ─> M8                     │
                ├─> M9 (M9.1–M9.5 need only M2)  │
                └─> M11 (needs M4 for presolve) ─┘

M15 ─┬─> M16 ─┐
     ├─> M17 ─┴─> M18 ─┐
     ├─> M19 ──────────┼─> M21 (release 0.3) ─> M22 ─> M23 ─> M24 (release 0.4)
     └─> M20 ──────────┘
```

- **M1** needs only M0. Within it, M1.9–M1.11 are not on M3's path and can follow later.
- **M3**, **M6.1–M6.6**, **M7** and **M9.1–M9.5** each need only M2 and can proceed in parallel.
- M6.7 onward (conic splitting) needs M5's projections for the cones beyond `NonNeg`; it can start
  on LP and QP cones before M5.
- M9.6 onward needs a solver to test against: M3 for LP and QP atoms, M5 for the rest.
- M10 needs every solver it selects among; its rules for a missing solver degrade as §17.3 says, so
  it does not wait for M11.
- **M13** (MILP and MIQP) needs M11's warm-started dual simplex and starts after release 0.1 (D16).
  M13.1–M13.3 need only M4 and may be written earlier if a track is idle.
- **M14** needs M13, M5's cones and M9's modelling language.
- **M16–M20** (nonconvex, local and black box) start after release 0.2 (D18). That is a choice of
  order, not a dependency. M16 needs only M7 and M1.9; M17 needs M9; M18 needs M16 and M17; M19
  needs M9.12, M10 and M11; M20 needs M7.10 and M1.9. Of these, M16, M17, M19 and M20 can proceed in
  parallel.
- **M22** (global) needs M13's search, M5's semidefinite cone, M17 and M18. **M23** needs M22 and
  M14.

## Every PR

- Haddock on every new export (100% floor). An algorithmic module's Haddock names its sources by
  §20 key. Doctests where an example is the clearest spec.
- New modules are placed in their §2.6 layer. A new layering rule comes with
  `lint/fixtures/{reported,allowed}` cases.
- A kernel or a per-iteration path comes with a `tasty-bench` benchmark and a baseline row; the
  allocation gate must pass (§4.6 rule 1).
- A module that ports an upstream implementation carries the header of §20.3 item 2 and a row in
  `THIRD-PARTY-NOTICES.md`.
- A default taken from another solver is documented at the setting, with the solver and version.
- Goldens, including iteration counts, are read before they are accepted, and the commit says why
  the output is right. A bug fixed along the way adds a corpus case (§14.3).
- A deferred decision whose trigger the step fires gets its answer in §18 in the same PR.

---

## M0 — infrastructure

Exit: CI green on an empty-but-wired tree (§16).

### M0.1 Skeleton

- `cabal.project` and the seven packages of §2.1, each a library with one stub module, a test suite
  with one passing test in a `Test.*` module, and a `CLAUDE.md`.
- `nesterov-prelude` and the mixins (§2.3); the two common stanzas in every `.cabal` (§2.4);
  `scripts/check-common-stanzas.sh`.
- Root `README.md`, `CLAUDE.md`, `CHANGELOG.md`, `LICENSE` (BSD-3-Clause, D12), `.gitignore`,
  `.ormolu`. The README names the solvers the library is modelled on (§20.3 item 5).

### M0.2 Lint and layering

- `.hlint.yaml` with the extension arguments, the seven rules of §2.6 (the `modules:` restrictions
  and the `functions:` restriction of rule 6), and `Control.Lens.**` banned.
- `lint/fixtures/{reported,allowed}` with at least one case per rule; `lint/check-layering.sh`.

### M0.3 CI

- `.github/workflows/ci.yml`: steps 1–3 and 5–6 of §2.8 (build, test, doctest, hlint and the two
  check scripts, ormolu), with the cabal store cached on the build plan, as in canopy.
- `.github/renovate.json`, actions only.

### M0.4 Haddock floor

- `scripts/check-haddock.py` and CI step 7.

### M0.5 Benchmark scaffolding and the allocation gate

- A `tasty-bench` suite per library package with one trivial benchmark, `Bench.*` modules,
  `-O2 -with-rtsopts=-T`; `bench/baseline/ghc-9.12.4.csv` per package.
- `scripts/check-allocation.py` and CI step 8.

### M0.6 The `checked` flag

- The cabal flag in `nesterov-linalg` and `nesterov` (§2.7); one indexing module
  (`Nesterov.LinAlg.Internal.Index`) that the kernels import, with a checked and an unchecked
  version chosen by source directory, not CPP; and the second test run in CI.

### M0.7 Notices

- `THIRD-PARTY-NOTICES.md` (empty table, policy text of §20.3), `scripts/check-notices.py`, CI
  step 9.

### M0.8 Corpus runner

- The format of `nesterov/test/corpus/` (a problem file and an expectation: outcome kind,
  objective, iteration count, solver), a runner that is a test suite, and CI step 10 on an empty
  corpus.

### M0.9 Bibliography, licences and data terms

- Check every unmarked entry of §20.2 against its publisher's page; the licences of §20.3 against
  each repository; the terms of each benchmark set of §15.2. Correct §20 and mark what was checked;
  empty §20.5's "not yet checked" paragraph.
- Read [AA00] and [ART03] and correct §3.6 items 1 and 9 where memory was wrong.
- No code.

---

## M1 — kernels

Exit: §14.1 passes; the numeric LDLᵀ is within 2× of QDLDL on the benchmark matrices (§16).

### M1.1 Vectors

- `Nesterov.LinAlg.Vector`: `axpy`, `dot`, scaling, the 1-, 2- and ∞-norms, copies and fills, over
  `Storable` vectors and their mutable forms in `ST` (D8), with phantom dimension tags (§4.1).
- The non-finite check of §4.6 rule 5.
- Properties against list implementations. Benchmarks; each allocates nothing.

### M1.2 Sparse matrices

- `Csc` and `SymCsc` with private constructors; the builder from triplets (sorted, duplicates
  summed); validation; transpose; products `Ax`, `Aᵀx` and the symmetric product from an upper
  triangle; symmetric permutation; column and row norms.
- A dense reference matrix type in the test suite, used by every later kernel test.

### M1.3 Linear operators

- `LinOp` (§4.1), with instances for `Csc`, a diagonally scaled operator, and a user function.

### M1.4 Symbolic analysis

- The elimination tree, its postorder, and column counts of `L` [DavisBook ch. 4]; `nnz(L)` and the
  flop estimate.
- Properties: counts equal those of a dense symbolic factorization.

### M1.5 Ordering

- Approximate minimum degree [AMD], with dense rows deferred. A port: header and notices row.
- Properties: the result is a permutation; fill is no worse than the natural order on a set of
  fixed matrices and within a tolerance of recorded values (golden).

### M1.6 Numeric LDLᵀ

- The up-looking factorization of §4.3 with expected pivot signs, dynamic regularization and a
  count of replaced pivots; in-place refactorization; forward, diagonal and backward solves. A port
  of QDLDL: header and notices row.
- The inertia mode of §4.3 (D24): wrong-sign or small pivots reported, not replaced. It is cheap
  now and used from M18.
- Properties against the dense reference, including quasidefinite, singular and indefinite inputs;
  in inertia mode, the reported inertia equals that of the test suite's dense reference whenever
  every pivot has its expected sign.

### M1.7 The linear-solver interface and refinement

- `LinearSolver`: a record of `analyze`, `factor`, `refactor`, `solve`, with the sparse LDLᵀ as its
  one implementation (D-deferred-1 adds others).
- Iterative refinement against the unregularized matrix with the stalling test (§4.3), returning
  the final residual norm.

### M1.8 Partial refactorization

- Refactor only the columns affected by a set of changed entries, by the elimination tree.
- Property: equal, bit for bit, to a full refactorization.

### M1.9 Dense factorizations

- Cholesky, Bunch–Kaufman LDLᵀ and Householder QR on column-major dense matrices [GVL].

### M1.10 Symmetric eigendecomposition

- Tridiagonalization and implicit QL. Properties: orthogonality and reconstruction to a tolerance,
  including repeated and clustered eigenvalues.

### M1.11 Krylov methods

- Conjugate gradients with a diagonal preconditioner; MINRES; LSQR and LSMR [LSQR, LSMR]; each as a
  state machine with a warm start and a caller-supplied tolerance.
- *(may split)* CG and MINRES first; the two least-squares methods second.

### M1.12 The QDLDL comparison

- `bench/reference/qdldl/`: a small C driver, built only by the benchmark script, that factors the
  same matrices. A script that reports the ratio.
- Profile and tune M1.6 (benchmark first, then ticky-ticky and `perf`, §15.3). Record the ratio in
  §15.1. **Answer D-deferred-1's first trigger** either way.

---

## M2 — problems

Exit: every Maros–Mészáros and Netlib problem loads; the verifier accepts reference solutions and
rejects perturbed ones (§16).

### M2.1 Cones, first set

- `Nesterov.Cone`: the `Cone` sum type, product layout by offsets, and for `Zero`, `NonNeg` and
  `Box`: dimension, dual, projection, distance (§5.3).
- Properties: idempotence, Moreau's identity (§14.1).

### M2.2 The conic problem

- `Problem` with the phantom `space` index (§13.1), `mkProblem` and `ProblemError`, the
  infinite-bound rule, and the constructors `lp` and `qp` (§5.1).

### M2.3 Outcomes

- `Claim`, `Solution`, the two certificates, `Measures`, `Outcome`, `StopReason`, `Report` (§5.4),
  with constructors exported as §13.2 requires.

### M2.4 The verifier

- `Nesterov.Verify`: the tests of §6.6 for points and certificates, the presets and their reduced
  tiers (D14).
- It measures the published `Outcome`, not solver state (§6.6, §3.7).
- Tests: hand-computed cases; exact rational recomputation on small problems (§14.2); a layering
  fixture for §2.6 rule 4; the hand-checked certificates of Primal's `certificates.md` (§3.7).

### M2.5 Analysis

- `Nesterov.Analyze`: the pass of §6.1 and the `Warning` type.

### M2.6 The transformation stack and scaling

- The `forward`/`backward` interface of §6.5.
- Ruiz equilibration as its first instance (§6.4), with cone-compatible row factors rounded to
  powers of two; a property that the scaled entries equal `rᵢ dⱼ aᵢⱼ` exactly.
- Property: `backward` of an exact solution is an exact solution.

### M2.7 MPS and QPS

- `Nesterov.IO.Mps`: free and fixed MPS with ranges, bounds and negative-upper-bound conventions,
  and the QPS quadratic section; a writer; round-trip properties.

### M2.8 The oracle form

- `Smooth`, `Composite`, `Simple` and `SmoothOutcome` (§5.2). Types only; M7 fills them.
- `Smooth`'s fields are laid out as the unconstrained case of `Nonlinear` (§22.3), so that M16 and
  M18 extend it without a breaking change.

### M2.9 Benchmark data

- `scripts/fetch-benchmarks.sh`, `bench/PINS` with a checksum, source and terms per archive (§20.4)
  for Netlib (feasible and infeasible) and Maros–Mészáros; `_data/` gitignored.
- A test, run nightly, that loads every problem and reports its analysis.

### M2.10 The benchmark harness

- `nesterov-bench run`: a set, a solver, settings; JSONL as in §15.3. `nesterov-bench report`:
  failure rates, shifted geometric means, performance profiles.
- `bench/reference/`: the pinned Python harness for Clarabel, OSQP, SCS and HiGHS writing the same
  JSONL, with each result passed through `nesterov-bench verify` (§15.3, §15.4).
- The timing discipline of §15.3: same timer boundaries for every solver, a discarded warm-up,
  nanoseconds stored, tracing off, solvers interleaved in one session.
- The nightly workflow.
- *(may split)* the Haskell harness first; the reference harness and nightly job second.

---

## M3 — interior point, LP and QP

Exit: at least 130 of 138 Maros–Mészáros problems `Solved Full`; every Netlib infeasible problem
returns a verified certificate (§16).

### M3.1 Solver interface and drivers

- `setup`/`step`/`claim` (§1.4), `Settings`, `Hooks`, the pure and `IO` drivers, the iteration
  record passed to the log callback.
- A scripted solver for tests, which later exercises fallbacks (M4.8).

### M3.2 The KKT system

- Assembly of the matrix of §7.3 from `P`, `A` and a block-diagonal `H`, with a fixed pattern;
  static regularization; the two-right-hand-side solve through M1.7; updating the `H` block through
  M1.8.

### M3.3 The embedding and the step

- Residuals of §7.1, the initial point, the `NonNeg` scaling, the predictor–corrector with
  `σ = (1 − α)³`, the step to the boundary (§7.2).
- Tests: small LPs and QPs with known solutions; the per-iteration benchmark allocates nothing.

### M3.4 Termination, certificates and `solve`

- The in-solver tests of §7.4.
- The first `solve`: scale, run, unscale, verify, and resume with tightened tolerances when only
  unscaling failed (§6.6).
- Tests: infeasible and unbounded problems return verified certificates.

### M3.5 Regularization and remedies

- Dynamic regularization thresholds and refinement tolerances tuned on the benchmark sets; the
  set-back counters of §6.7 for this solver; the local remedies of §7.5.

### M3.6 The `Box` cone

- Two-sided rows without doubling `A` (§7.2); `qp` in OSQP's form goes through it.

### M3.7 Corpus and first campaign

- Netlib and Maros–Mészáros known-answer tests in the nightly job; a first set of corpus cases with
  iteration goldens in CI.
- The campaign against Clarabel; results and the per-problem failures recorded in §15.1.

### M3.8 Dense columns and normal equations

- Detection of dense columns and the Schur-complement solve [KDA96]; normal equations when the
  symbolic analysis prefers them (§7.3).

---

## M4 — robustness

Exit: §14.2 passes; no problem solved at M3 is lost; the failure rate on Maros–Mészáros is no worse
than Clarabel's (§16).

### M4.1 Presolve framework

- The `Reduction` type, the stack, postsolve of primal and dual values (§6.2), and the
  solution-preservation property over random stacks.

### M4.2 Row and column reductions

- Empty rows and columns, fixed variables, singleton rows to bounds, trivial infeasibility and
  unboundedness.

### M4.3 Bounds and duplicates

- Duplicate rows, range tightening, bound tightening and forcing constraints on linear rows, free
  and implied-free column singletons.

### M4.4 Linear dependency

- Removal of dependent equalities by rank-revealing sparse elimination on `[A | b]` [Andersen95];
  inconsistent dependent rows give a certificate. Corpus cases: `x = 2, 2x = 5`, and the presolve
  cases of §3.7 (a negative reduced right-hand side; a certificate valid only for tightened bounds).

### M4.5 Presolve certificates

- Every infeasibility or unboundedness concluded in presolve yields a certificate in the original
  space, verified; on failure, presolve is abandoned for that solve (§6.2).

### M4.6 The dualizer

- Formation of the dual for linear and second-order cones as a transformation; the choice by
  symbolic cost (§6.3); an override in `Settings`.

### M4.7 Second chance and stalls

- The reduced tier applied to best iterates; `Stalled` with its indication (§5.4, §6.6); set-back
  limits (§6.7).

### M4.8 Fallback

- `Plan` as an ordered list with reasons, executed with warm starts between entries; the
  interior-point fallbacks of §11.3. Tests with the scripted solver of M3.1.

### M4.9 Metamorphic tests and hard generators

- The properties of §14.2 and the generators of §14.3, in the test suite at small sizes and in the
  nightly job at larger ones.

### M4.10 The eliminator

- The general eliminator with fill and pivot guards, off by default. Benchmark with it on.
  **Answer D-deferred-5.**

---

## M5 — cones

Exit: at least 90% `Solved` on the CBLIB and SDPLIB subsets, where a subset is the problems that
Clarabel solves within the time limit, fixed and pinned in M5.3 and M5.5 (§16).

### M5.1 Second-order cone

- Interior tests, the Nesterov–Todd scaling, step length, projection and distance; the KKT block as
  a dense block first.

### M5.2 Sparse expansion

- The diagonal-plus-rank-two expansion of the second-order block in the KKT matrix [ECOS] (from the
  paper; §20.3).

### M5.3 CBF

- `Nesterov.IO.Cbf`: reader and writer for the cones of §5.3. CBLIB in `bench/PINS`; the subset
  fixed.
- Primal as an optional reference in `bench/reference/` (§15.4), pinned to a PyPI release.

### M5.4 Semidefinite cone

- Scaled-triangle storage, the Nesterov–Todd scaling from two Cholesky factors and an SVD, step
  length, projection by M1.10.

### M5.5 SDPA

- `Nesterov.IO.Sdpa`: the sparse format. SDPLIB in `bench/PINS`; the subset fixed.

### M5.6 Chordal decomposition

- Aggregate sparsity pattern, chordal extension, clique tree, clique merging, the decomposed
  problem as a transformation, and completion of the dual on the way back [VA15, COSMO].
- *(may split)* decomposition without merging first; merging and completion second.

### M5.7 Exponential cone

- Barrier, gradient and Hessian products; dual scaling; the neighbourhood line search (§7.2);
  projection by a scalar Newton iteration.

### M5.8 Power cones

- `Power` and `GenPower`, as M5.7.

### M5.9 Primal–dual scaling

- The scaling and higher-order corrector of [DA22] for the nonsymmetric cones; the dual scaling
  kept as a remedy (§7.5). Compare on CBLIB and record.

---

## M6 — first-order

Exit: the [OSQPBench] classes at `Low` and `Medium` with a failure rate no worse than OSQP's (§16).

### M6.1 ADMM core

- The iteration of §8.1 with a direct solve, the `ρ` vector, in-solver termination.

### M6.2 Adaptation and infeasibility

- `ρ` adaptation with numeric refactorization in place; infeasibility detection [Banjac19].

### M6.3 Polishing

- Active-set guess, the reduced KKT solve with refinement, acceptance by the verifier.

### M6.4 Warm start and updates

- Starting from a given point; updating `q`, `b` and bounds without refactoring, and values of `P`
  and `A` with a numeric refactorization.

### M6.5 Indirect variant

- Conjugate gradients on the reduced system, warm-started, with the tolerance schedule.

### M6.6 The OSQP benchmark classes

- The seven generators of [OSQPBench] in `nesterov-bench`, the SuiteSparse lasso and Huber
  problems and the parametric problems in `bench/PINS`; the campaign against OSQP.

### M6.7 Conic splitting core

- The embedding and Douglas–Rachford iteration of [SCS21] with a direct solve and the projections
  of M2.1 and M5; certificates.

### M6.8 Acceleration

- Anderson acceleration with the safeguards of [AA20]; adaptive dual scale.

### M6.9 Splitting, indirect

- The matrix-free variant over `LinOp`.

### M6.10 PDHG

- The base iteration with diagonal preconditioning, adaptive step sizes, the primal weight and
  adaptive restarts [PDLP].

### M6.11 PDHG, completed

- Infeasibility detection, feasibility polishing, and the restarted Halpern variant [cuPDLPx];
  compare the two schemes and keep one as the default.

---

## M7 — smooth

Exit: the known-answer suite; a standard unconstrained test set solved to gradient tolerance (§16).

### M7.1 Line-search interface

- The state machine of §9.1; backtracking and the exact search for quadratics; a suite of test
  functions with known minimizers, shared by every later step.

### M7.2 Moré–Thuente

### M7.3 Hager–Zhang

### M7.4 Gradient methods and the smooth driver

- Gradient descent, Nesterov acceleration with adaptive restart; termination (§9.3); the drivers
  for the oracle form.

### M7.5 L-BFGS

### M7.6 Nonlinear conjugate gradients

### M7.7 Newton

- Modified Cholesky for dense Hessians, regularized LDLᵀ (M1.7) for sparse ones.

### M7.8 Newton–CG

### M7.9 Newton with equality constraints

### M7.10 L-BFGS-B

### M7.11 Proximal operators

- The library of §9.4, each with the test `prox` = argmin by a generic solver at random points.

### M7.12 Proximal gradient and FISTA

---

## M8 — specialized

Exit: each beats the general solver on its structure in the benchmarks (§16).

### M8.1 Linear solve

- Unconstrained and equality-constrained QPs by one refined KKT solve, with detection of
  unboundedness and inconsistency as certificates.

### M8.2 Least squares

- Sparse least squares through the augmented system or normal equations, chosen by symbolic cost;
  LSMR for operators; equality constraints and a Tikhonov term.

### M8.3 Nonnegative least squares

### M8.4 Lasso and elastic net

- Coordinate descent with active-set cycling and screening [Glmnet]; a regularization path.

### M8.5 Dual active set

- [GoldfarbIdnani] for small dense strictly convex QPs with factor updates [DAQP]; warm start from
  an active set.

### M8.6 Scalar problems and projections

- Brent's method and golden section; projections onto the simplex and norm balls.

### M8.7 Benchmarks

- For each of M8.1–M8.5, a benchmark against the interior-point method on its structure, with the
  crossover sizes recorded for M10.4.

---

## M9 — the modelling language

Exit: §14.5 passes; the continuous [CVXPYBench] problems match CVXPY's objective values (§16).

### M9.1 Indices and the rules

- The kinds, `Comp`, `Plus`, `Flip`, the sign families, `IsConvex`/`IsConcave`/`IsAffine`; `Expr`
  and `Data` over a hashed `Term`; `Shape`; the `Internal` module and its layering fixture (§12.2).
- `scripts/check-dcp-rejects.sh`, CI step 4, and the first rejected fixtures (§14.5). The prototype
  of §12.2 is the starting point.

### M9.2 Error placement

- A `Valid` constraint on each atom's result so that the error is reported at the atom; the texts
  of every `TypeError`, each with a fixture.

### M9.3 Vector operators

- `Nesterov.DCP.Linear`: the vector and metric rows of §12.5's table, with `linear`'s fixities;
  `constant`, the `Data` constructors and `lit` (§12.4).

### M9.4 Matrix operators and shapes

- The matrix rows of the table; `pack` and `unpack`; shapes sized at run time; sparse `Data`.

### M9.5 Models

- `Model`, variables, constraints, `Dual`, `Query`, the rank-2 `solveModel` signature (§12.6),
  with canonicalization stubbed.

### M9.6 Canonicalization, linear

- The canonicalizer with memoization on term hashes; affine atoms and the `NonNeg` atoms of §12.3;
  `solveModel` end to end on LPs.

### M9.7 Quadratic and second-order atoms

- Quadratic forms kept in `P` (D1); the `SecondOrder` atoms; structure notes for the classifier.

### M9.8 Exponential and power atoms

### M9.9 Semidefinite atoms and constraints

### M9.10 The dynamic interface

- `DExpr`, `check`, `DcpError` (§12.8); the exhaustive agreement test between the type families and
  `check` (§14.5).

### M9.11 Atoms are what they claim

- The numerical convexity, sign and monotonicity tests for every atom, and the
  `minimize atom(x) subject to x = x₀` test.

### M9.12 Parameters

- `Param`, `compile`, `resolveWith` over sessions (§12.7; needs M10.5, or M6.4 for a first version).

### M9.13 The CVXPY benchmark problems

- The ten continuous problems of [CVXPYBench] written in this language, with objective values
  compared to CVXPY's from the reference harness; a compile-time benchmark of a hundred-constraint
  model (§17.4).

---

## M10 — front end

Exit: automatic selection is within 10% of the best single solver's shifted geometric mean on every
set (§16).

### M10.1 Classification

- Class, structure and size from the analysis and the symbolic factorization (§11.1).

### M10.2 Capabilities

- The table of §11.2 as data, and the test that exercises each claim.

### M10.3 Selection

- `plan` with the rules of §11.3, reasons, `explain`; the golden table of plans (§14.4).

### M10.4 Thresholds

- Tune every constant of §11.3 from the campaigns of M3.7, M6.6 and M8.7; record each with its
  benchmark; remove "estimate" from §11.3.

### M10.5 Sessions

- `withSession`, `update`, `resolve` across the interior-point, ADMM and splitting solvers (§11.4).

### M10.6 The oracle form

- Selection among the methods of §9 by dimension, available derivatives and the `Simple` term.

### M10.7 Campaign

- Automatic selection against each single solver on every set; the exit measurement.

---

## M11 — simplex

Exit: the Netlib feasible set solved to a basic solution; crossover from the interior-point
solution on all of it (§16).

### M11.1 Sparse LU

- Markowitz pivoting with a threshold; forward and backward transformations with sparse right-hand
  sides.

### M11.2 Updates

- Forrest–Tomlin updates and the refactorization triggers.

### M11.3 Dual simplex, phase two

- Bounded variables, the two-pass ratio test with bound flipping, basis bookkeeping.

### M11.4 Phase one and the starting basis

- A dual phase one; a crash basis.

### M11.5 Pricing and degeneracy

- Dual steepest edge [ForrestGoldfarb]; cost perturbation and its removal; the set-backs of §6.7.

### M11.6 Warm starts

- Start from a given basis; add rows and change bounds in a session and re-solve (§21's
  requirement).

### M11.7 Crossover

- From an interior solution to a basis and a simplex clean-up [AY96]; rule 4 of §11.3.

### M11.8 Campaign

- Netlib and Mittelmann's LP sets against HiGHS.

---

## M12 — release

Exit: §15.1's release targets met, or the gap explained in DESIGN.md (§16).

### M12.1 The full campaign

- Every set of §15.2 against every reference solver, on stated hardware; the report committed
  under `bench/results/`.

### M12.2 Hardening

- One PR per failure class found in M12.1, each adding corpus cases. This step repeats until the
  failure rates meet §15.1 or the remainder is explained.

### M12.3 Results for [CVXPYBench]

- A converter from this harness's JSONL to that repository's layout, written after reading its
  contribution guide.

### M12.4 Documentation

- A tutorial per entry point (raw problems, the modelling language, smooth problems), as doctested
  Haddock; a page mapping each solver to the papers to cite (§20.3 item 5).

### M12.5 Packaging

- **Answer D-deferred-2.** `cabal check` clean, `tested-with`, bounds, source distributions built
  and tested in CI.

### M12.6 Release 0.1

- Changelog, tags, Hackage candidates, then the release.

---

## M13 — MILP and MIQP

Exit: the MILP and MIQP corpus of §21.9 at its known optima; on the MIPLIB subset, a solved count no
worse than half of HiGHS's (§16).

### M13.1 The mixed problem

- `MixedProblem`, `VarKind`, `Sos`, `mkMixedProblem` (§21.2); `MixedOutcome` and `Exhausted`
  (§21.3). Types and validation only.

### M13.2 The incumbent verifier

- In `Nesterov.Verify`: rounding with the integrality tolerance, then rows and cones at the preset,
  and SOS and semi-continuous conditions exactly (§21.3). Disjunctions follow in M14.3.
- Tests: the hand-built points of §21.9.

### M13.3 Safe bounds

- The dual bound of [NeumaierShcherbina04] for a dual point with a measured residual and finite
  variable bounds; the fallback to a verified dual objective.
- Property: never above the exact rational optimum of random bounded LPs, with the dual perturbed.

### M13.4 MPS integrality

- `MARKER INTORG`, the `BV`, `LI`, `UI` and `SC` bounds, and the `SOS` section in
  `Nesterov.IO.Mps`; round trips. The small MIPLIB instances and the MIPLIB subset in `bench/PINS`,
  with the subset fixed before any measurement (§21.9).

### M13.5 The search

- `Nesterov.Mixed.Search`: nodes as bound changes plus a warm start, `step` as one node, best-bound
  selection with plunging, node-limit and time-limit stops, `Report` (§21.5).
- Most-fractional branching as a placeholder; pruning on M13.3's bounds; incumbent polishing.
- Tests: the brute-force property of §21.9 on random binary problems; node counts as goldens.

### M13.6 Integer presolve

- The root reductions of §21.4 and the clique table; each reduction's inverse for points.
- Metamorphic: presolve on and off give the same outcome kind and objective.

### M13.7 Branching

- Reliability pseudo-costs initialized by strong branching [AchterbergKochMartin05]; SOS branching
  [BealeTomlin70]; semi-continuous branching.

### M13.8 Cuts

- Gomory mixed-integer [Gomory60], MIR [MarchandWolsey01], knapsack cover, clique, implied bound;
  the safety checks of §21.5; separation rounds at the root.
- *(may split)* Gomory and MIR first; covers, cliques and implied bounds second.

### M13.9 Heuristics

- Rounding, diving, the feasibility pump [FGL05], RINS [DRL05]; work limits; the seeded generator.

### M13.10 MIQP

- The active set (§10.1) and the interior-point method as node solvers; `plan`'s node-solver choice
  (§21.6).
- The convex MIQP instances of QPLIB in `bench/PINS`.

### M13.11 Front end and settings

- `MixedSettings` with the defaults of §21.6, each checked against its source; `plan`'s rule for
  integer structure; sessions' `addRows` and `changeBounds`.

### M13.12 Campaign

- The corpus of §21.9 and the MIPLIB subset against HiGHS and SCIP, with every reference incumbent
  verified. **Answer D-deferred-11** if its trigger fires.

---

## M14 — mixed-integer conic

Exit: on the CBLIB mixed-integer subset, a solved count no worse than Pajarito's; the [CVXPYBench]
MIP problems match (§16).

### M14.1 Branch and bound over the interior-point method

- The interior-point method as a node solver for conic relaxations, with infeasible nodes closed by
  its certificates [Bonmin08].

### M14.2 Outer approximation

- The MILP master over M13's search; `K*` cuts from the fixed-integer subproblem's dual or
  certificate [Pajarito]; disaggregated second-order cones [LYBV16]; the choice and the fallback
  between M14.1 and M14.2 in `plan` (§21.5).
- CBF `INT` in `Nesterov.IO.Cbf`; the CBLIB mixed-integer subset fixed in `bench/PINS`.

### M14.3 Disjunctions

- `Disjunction` in `MixedProblem`; branching on disjuncts; big-M from bounds under the limit; the
  perspective hull [Balas79, CeriaSoares99]; the verifier's disjunction check.
- Tests: the three treatments give the same outcome on small disjunctive problems.

### M14.4 `MixedModel`

- `intVar`, `boolVar`, `semiCont`, `sos1`, `sos2`, `disjunction`, `implies`, `liftModel`,
  `solveMixed`, `MixedModelOutcome` (§21.7), with should-not-compile fixtures for integer constructs
  in `Model` and for `dual` in `MixedModel`.

### M14.5 Campaign

- CBLIB mixed-integer against Pajarito and Primal; the [CVXPYBench] MIP problems against CVXPY's
  references.

---

## M15 — release 0.2

Exit: §21.9's sets reported against every reference (§16).

### M15.1 The mixed-integer campaign

- Every set of §21.9 against every reference, on stated hardware; the report under
  `bench/results/`.

### M15.2 Hardening

- One PR per failure class found in M15.1, each adding corpus cases, as M12.2.

### M15.3 Documentation and release

- A tutorial for mixed-integer models; the citation page extended to §21's sources; changelog,
  Hackage candidates, then the release.

---

## M16 — trust region and nonlinear least squares

Exit: every Moré–Garbow–Hillstrom problem to gradient tolerance from its standard start; every NIST
StRD nonlinear regression problem from both starts with at least as many correct digits as MINPACK
(§16). Starts after release 0.2 (D18).

### M16.1 Bibliography, licences and data terms for §22

- M0.9's procedure for everything §20.5 lists as added on 2026-12-09: the "Nonconvex optimization"
  entries of §20.2, the software rows of §20.3 from Ipopt to COCO, the terms of §22.13's sets, and
  the statements of §22.2 about other systems. Correct and mark them.
- No code.

### M16.2 Local outcomes and the KKT verifier

- `LocalOutcome`, `Order`, `LocalSolution`, `InfeasiblePoint` (§22.5), with constructors exported
  as §13.2 requires for `Outcome`.
- In `Nesterov.Verify`: the first-order KKT tests at the presets, and the second-order test by the
  inertia of the active-set KKT matrix.
- Tests: the hand-built points of §22.13, including a saddle point that passes first order only.

### M16.3 Trust-region interface and Steihaug–CG

- The trust-region state machine (radius update, acceptance ratio) beside §9.1's line searches;
  Steihaug–CG over Hessian–vector products [Steihaug83].

### M16.4 Moré–Sorensen and bounds

- The exact subproblem for small dense problems through M1.10 [MoreSorensen83]; the projected step
  for bounds; the trust-region row of §11.3's oracle selection (M10.6).

### M16.5 Least-squares form and Levenberg–Marquardt

- The residual form; Levenberg–Marquardt with Moré's scaling [More78], with steps through M8.2's
  sparse least squares or LSMR.

### M16.6 Robust losses and geodesic acceleration

- Huber, Cauchy, soft-ℓ₁ and arctan losses with the correction of [Triggs00]; geodesic acceleration
  [Transtrum12] as an option.

### M16.7 Campaign

- MGH and NIST StRD in `bench/PINS`; the reference harness runs SciPy's `least_squares` and
  `minimize` (§22.13); results recorded in §22.13.

---

## M17 — expressions and derivatives

Exit: derivatives equal exact rational evaluation on random graphs; the cost ratios of [Griewank08]
met by benchmark (§16).

### M17.1 `Nesterov.Expr`

- Move the untyped term from `Nesterov.DCP.Internal` to `Nesterov.Expr` in `nesterov` (D20, §2.6
  rule 5), with the layering fixture updated. The typed layer is unchanged.
- The nonconvex atoms of §22.4, each with its domain, smoothness flag and derivative rules; the
  hash-consed graph and its topological order.

### M17.2 Interval evaluation

- Interval extensions of every atom with outward rounding by one ulp per operation (§22.4); interval
  convexity of each atom on a box.
- Property: enclosure at sampled points, in exact arithmetic where the atom is rational.

### M17.3 Reverse mode

- The tape in `ST`, forward and reverse sweeps, `OutOfDomain` as a value; allocation-free
  re-evaluation, with a benchmark and baseline row.

### M17.4 Sparse Jacobians and Hessians

- Patterns from the graph; colorings [Gebremedhin05]; compressed Jacobians; forward-over-reverse
  Hessians of the Lagrangian with star coloring.
- *(may split)* Jacobians first; Hessians second.

### M17.5 Nonlinear models

- `NExpr` with its `Num`, `Fractional` and `Floating` instances; `nlVariable`, `intVariable`,
  constraints, `fromDCP`, `NModel`, and compilation to `NonlinearProblem` and `Nonlinear` (§22.3,
  §22.12).
- A test that `linear`'s own operators work on `V3 (NExpr m Identity)`.

### M17.6 The `.nl` reader

- `Nesterov.IO.Nl`: the text and binary forms of [Gay05], into `Nesterov.Expr`; round trips through
  a writer. Hock–Schittkowski and the CUTE subset of [VanderbeiAMPL] in `bench/PINS`, with the subset
  fixed.

---

## M18 — local NLP

Exit: on Hock–Schittkowski and the CUTE subset, a failure rate no worse than Ipopt's plus five
points (§16).

### M18.1 The NLP KKT system

- Assembly of the primal-dual matrix of §22.7 with a fixed pattern; factorization in inertia mode
  (M1.6); the inertia correction of [Ipopt] on `δ_w` and `δ_c`.

### M18.2 Interior-point core

- Slacks, the barrier problem, the primal-dual step, fraction to the boundary, the monotone barrier
  update, the in-solver termination; the problems of §22.13 that are convex reach the convex core's
  objective.

### M18.3 Filter line search

- The filter, the switching condition, second-order corrections [FletcherLeyffer02].

### M18.4 Restoration

- The ℓ₁ restoration problem as a nested solve; `LocallyInfeasible`; corpus cases of infeasible
  NLPs.

### M18.5 Robustness

- Gradient-based scaling with power-of-two factors; the analysis of §22.6; the set-backs and the
  fallback chain; L-BFGS in place of the Hessian.

### M18.6 Adaptive barrier

- The update of [NWW09] as an option; benchmark against the monotone one and record the default.

### M18.7 SQP

- The active-set SQP with damped BFGS and QP subproblems through M8.5; warm starts; sessions for
  sequences of NLPs.

### M18.8 Selection

- `planNonlinear` with the rules of §22.11, including the DCP rule (D25); `solveNonlinear`,
  `minimizeLocal`, `solveNL`; the golden table of plans.

### M18.9 Multistart

- Seeded scrambled Sobol starts [JoeKuo08] (the generator from M20.1, moved earlier if M20 has not
  started) and clustering [RinnooyKanTimmer87].

### M18.10 Campaign

- Hock–Schittkowski and the CUTE subset against Ipopt, with every point through the KKT verifier.
  **Answer D-deferred-12 and D-deferred-13** if their triggers fire.

---

## M19 — sequential convex methods and structure

Exit: [ShenDCCP]'s examples reach the published values; the network simplex beats the dual simplex
on the min-cost-flow set (§16).

### M19.1 The DC interface

- `Nesterov.DCP.DC`: `minimizeDC`, `(<=~)`, with should-not-compile fixtures for a concave part
  where a convex one is required (§13.13).

### M19.2 The convex–concave procedure

- Linearization as parameters of a compiled model (M9.12); the penalty variant with a growing weight
  [Lipp16]; `LocallyOptimal Critical`.

### M19.3 Several objectives

- `paretoWeighted` and `paretoEpsilon` over parametrized models; the dominance filter; a test that
  both agree on the supported points of convex problems.

### M19.4 Network simplex

- Recognition of node–arc incidence structure (§10.8); spanning-tree bases with strongly feasible
  pivots [AhujaMagnantiOrlin]; certificates; rule 3 of §11.3 and the capability row (§11.2).

### M19.5 Campaign

- Generated min-cost-flow, transportation and assignment instances against the dual simplex and
  HiGHS.

---

## M20 — black box

Exit: on BBOB, CMA-ES and BOBYQA no worse than pycma and PRIMA; Bayesian optimization no worse than
BoTorch's default at small budgets (§16, §22.13).

### M20.1 The package and ask/tell

- `nesterov-blackbox`: `BlackBox`, `Observation`, `setup`/`ask`/`tell`/`best`, the pure driver and
  the `IO` driver with `async`, resumption by replay, `BlackBoxOutcome` (§22.10).
- The seeded `splitmix` generator in settings (D21); scrambled Sobol sequences [JoeKuo08].

### M20.2 Test functions and the reference harness

- The BBOB functions ported from [COCO] (header and notices row), with classic small functions;
  pycma, PRIMA and BoTorch in `bench/reference/`.

### M20.3 Nelder–Mead

- With adaptive parameters [GaoHan12] and restarts.

### M20.4 BOBYQA

### M20.5 COBYLA

### M20.6 CMA-ES

- With IPOP and BIPOP restarts [Hansen16].

### M20.7 Differential evolution

### M20.8 Gaussian processes

- Kernels, input and output transforms, the posterior through M1.9's Cholesky with growing jitter,
  the marginal likelihood and its gradient, the priors of [Hvarfner24], fitting by M7.10.
- Tests against a dense closed form and finite differences.

### M20.9 The Bayesian optimization loop

- Log expected improvement, upper confidence bound and probability of improvement with hand-written
  gradients; acquisition optimization from raw Sobol candidates; the initial design; the fallbacks
  of §22.10.

### M20.10 Noise, batches and constraints

- Noise models; log noisy expected improvement; Monte Carlo batch acquisition over fixed base
  samples; constraint GPs and failed evaluations.

### M20.11 Mixed inputs and trust regions

- Integer and categorical inputs; TuRBO [TuRBO].

### M20.12 Selection and campaign

- `planBB` (§22.10); BBOB in dimensions 2 to 20 against the references over many seeds in the
  nightly job.

---

## M21 — release 0.3

Exit: §22.13's local and black-box sets reported against every reference (§16).

### M21.1 The campaign

- M16.7, M18.10, M19.5 and M20.12 rerun together on stated hardware; the report under
  `bench/results/`.

### M21.2 Hardening

- One PR per failure class, each adding corpus cases, as M12.2.

### M21.3 Documentation and release

- Tutorials for nonlinear models, least squares, the convex–concave procedure and black-box
  optimization; the citation page extended to §22's sources; changelog, Hackage candidates, then the
  release.

---

## M22 — global optimization

Exit: on the GLOBALLib and nonconvex QPLIB continuous subsets, a solved count no worse than half of
SCIP's, and no reported optimum below a known one (§16).

### M22.1 Bound tightening

- Feasibility-based tightening by forward and backward interval propagation (M17.2) at every node;
  optimization-based tightening at the root with a work limit; tightening by reduced cost.

### M22.2 Relaxations

- Convexity of subexpressions on a box; exact canonicalization of convex parts (§12.6); McCormick
  envelopes, secants and tangents; outward rounding of every coefficient (§22.9).
- Property: each relaxation is below the objective at sampled feasible points (§22.13).

### M22.3 αBB

- Interval Hessians and the αBB underestimator [alphaBB] for the remaining terms.

### M22.4 Spatial branching

- `Nesterov.Global.Search` over §21's search: branching variable and point, pseudo-costs, safe
  bounds, incumbents by M18 at selected nodes; `solveGlobal`, `solveGlobalM`.
- Tests: the brute-force property for nonconvex box QPs (§22.13); node counts as goldens.

### M22.5 Shor and moment bounds

- The Shor relaxation for QCQP and the moment relaxation for polynomials, through the semidefinite
  interior-point method; the rigorous correction of [Jansson08].

### M22.6 Campaign

- GLOBALLib and the nonconvex continuous part of QPLIB, read as `.nl` and fixed in `bench/PINS`,
  against SCIP and Couenne, with every reference incumbent verified.

---

## M23 — MINLP

Exit: on the MINLPLib subset, a solved count no worse than half of SCIP's (§16).

### M23.1 Integers in the spatial search

- §21's integer presolve, cuts on linear rows and heuristics, with M18 polishing incumbents.

### M23.2 Convex MINLP

- Outer approximation with gradient cuts for convex nonlinear constraints, proved convex by the DCP
  check or by interval analysis (§22.9).

### M23.3 Integer nonlinear models

- `intVariable` in `NModel`, `solveGlobalM` with integers.

### M23.4 Campaign

- The MINLPLib subset, fixed in `bench/PINS`, against SCIP and Couenne.

---

## M24 — release 0.4

Exit: §22.13's global sets reported against every reference (§16).

### M24.1 The global campaign

### M24.2 Hardening

- As M12.2.

### M24.3 Documentation and release

- A tutorial for global optimization; changelog, Hackage candidates, then the release.
