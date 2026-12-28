# Nesterov — Implementation plan

The milestones of DESIGN.md §18, broken into steps. **Each step is one pull request**: it builds
with `-Werror`, passes every CI step that exists at that point, adds its `CHANGELOG.md` line, and
updates `DESIGN.md` in the same commit if it changes a decision (§2.9). Section references (§) are
to DESIGN.md. Steps are numbered `M<n>.<k>` and are in dependency order within a milestone. A step
marked *(may split)* is expected to review as two PRs; where to cut is stated.

Nothing is built yet.

## Tracks

```
M0 ─> M1 ─> M2 ─> M3.1 ─┬─> M3.2– ─> M4 ─> M5 ─────────────┐
                        ├─> M6 (M6.7– need M5; see below)  │
                        ├─> M7 (exceptions: see below)     ├─> M10 ─> M11.6–M11.8 ─> M12 ─> M13 ─> M14 ─> M15
                        ├─> M8 (M8.3, M8.4, M8.7 need M3)  │
                        ├─> M9 (M9.7 needs M5.1;           │
                        │       M9.12–13 need M10.5)       │
                        └─> M11.1–M11.5 (need M4) ─────────┘

M15 ─┬─> M16 ─┬─> M18 ─┐                 (M16 and M17 each feed both M18 and M19)
     ├─> M17 ─┤        │
     │        └─> M19 ─┼─> M21 (release 0.3) ─> M22 ─> M23 ─> M24 (release 0.4)
     └─> M20 ──────────┘
```

- **M1** needs only M0. Within it, M1.9–M1.11 and M1.13 are not on M3's path and can follow later,
  but other tracks need them: M5.4 needs M1.9 and M1.10 (with its SVD); M6.5 and M6.9 need M1.11's
  conjugate gradients; M7.7, M8.2, M8.5, M9.7 (`psd`) and M13.10 need M1.9.
- **M3**, **M6.1–M6.6**, **M7**, **M8** and **M9.1–M9.5** each need M2 and M3.1 (the solver
  interface, `Settings`, `Hooks` and the drivers, which every solver and `solveModel` run through)
  and can proceed in parallel once M3.1 lands, with these exceptions: M7.11's `prox` test uses
  M8.6's projections and a generic solver (M3); M7.12 compares logistic regression with M5.7 (its
  loss needs the `Exponential` cone) and Huber regression with M3; M8.3 and M8.4 test against M3;
  and M8.7 benchmarks against M3. M8.2 also needs M1.11's LSMR, and M9.7's second-order atoms need
  M5.1's `SecondOrder` cone.
- M6.7 onward (conic splitting) needs M5's projections for the cones beyond `NonNeg`; it can start
  on LP and QP cones before M5. M6.11's campaign against the IPM needs M3.6 and M4 as well, since
  MIPLIB's LP relaxations have bounds and need presolve.
- M7.11 needs M5's projections for its cone indicators and their conjugates, besides M8.6 and M3.
- M9.12 and M9.13 need M10.5. That is not a cycle between milestones: M10 needs M9.1–M9.11 only,
  and M9.12–M9.13 follow M10.5.
- M9.6 onward needs a solver to test against: M3 for LP and QP atoms, M5 for the rest.
- M10 needs every solver it selects among; its rules for a missing solver degrade as §19.3 says, so
  it does not wait for M11. M11.1–M11.5 need only M4; M11.6 extends M10.5's sessions and M11.7
  changes rule 4 of M10.3, so they follow M10.
- **M13** (MILP and MIQP) needs M11's warm-started dual simplex and starts after release 0.1 (D16).
  M13.1 and M13.2 need only M4, and M13.3 needs M4 and M5.1 (its tests use `SecondOrder` blocks);
  they may be written earlier if a track is idle.
- **M14** needs M13, M5's cones and M9's modelling language.
- **M16–M20** (nonconvex, local and black box) start after release 0.2 (D18), and M16.1 (the
  checks of §22.5 for §14) comes before all of them: M17, M18, M19.3–M19.5 and M20 cite what it
  checks, and M17.6's scope depends on its choice of CUTE source. For M16 that is
  a choice of order; M17, M18 and M20 also depend on parts of M13 and M14. M16 needs M7,
  M1.9–M1.11 and M1.13, M8.2 (M16.5) and M10.6 (M16.4); M17 needs M9, M13.1 (`VarKind` for M17.6,
  `MixedOutcome` and `unsolved` for M17.5), M13.3 (M17.2) and M14.4 (`MixedModelOutcome`, for
  `solveGlobalM` in M17.5); M18 needs M16, M17, M1.13 and M8.5 (M18.7); M19 needs M9.12, M10 and
  M11, and M19.2 also needs M16.2's `LocallyOptimal` and M17.1–M17.3's derivatives, so it follows
  M16 and M17 (M19.3 and M19.4 do not); M20 needs M7.10, M1.9, M1.10 and M13.9's generator. Of
  these, M16, M17 and M20 can proceed in parallel, and M19.3–M19.5 with them.
- **M22** (global) needs M13's search, M14.1 (`Psd`'s safe bound and the IPM as a node solver, for
  M22.4 and M22.5), M5's semidefinite cone, M17 and M18. **M23** needs M22 and
  M14.

## Every PR

- Haddock on every new export (100% floor). An algorithmic module's Haddock names its sources by
  §22 key. Doctests where an example is the clearest spec.
- New modules are placed in their §2.6 layer. A new layering rule comes with
  `lint/fixtures/{reported,allowed}` cases.
- A kernel or a per-iteration path comes with a `tasty-bench` benchmark and a baseline row; the
  allocation gate must pass (§4.6 rule 1).
- A module that ports an upstream implementation carries the header of §22.3 item 2 and a row in
  `THIRD-PARTY-NOTICES.md`.
- A default taken from another solver is documented at the setting, with the solver and version.
- Goldens, including iteration counts, are read before they are accepted, and the commit says why
  the output is right. A bug fixed along the way adds a corpus case (§16.3).
- A deferred decision whose trigger the step fires gets its answer in §20 in the same PR.

---

## M0 — infrastructure

Exit: CI green on an empty-but-wired tree (§18).

### M0.1 Skeleton

- `cabal.project` and the seven packages of §2.1, each a library with one stub module, its own
  copy of the root `LICENSE` in `license-files` (`cabal sdist` and `cabal check` refuse a path
  outside the package directory), a check in CI that the copies equal the root, a test suite
  with one passing test in a `Test.*` module, and a `CLAUDE.md`.
- `nesterov-prelude` and the mixins (§2.3); the two common stanzas in every `.cabal` (§2.4);
  `scripts/check-common-stanzas.sh`.
- Root `README.md`, `CLAUDE.md`, `CHANGELOG.md`, `LICENSE` (BSD-3-Clause, D12), `.gitignore`,
  `.ormolu`. The README names the solvers the library is modelled on (§22.3 item 5).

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

- The cabal flag in `nesterov-linalg` and `nesterov`, and in `nesterov-blackbox` when M20 creates
  it, set together by `cabal.project.checked`'s constraints rather than by `-f` (§2.7); one indexing
  module (`Nesterov.LinAlg.Index`, exposed so that kernels in `nesterov` can import it, §2.6 rule 6)
  with a checked and an unchecked version chosen by source directory, not CPP; and the second test
  run in CI, with a test that the checked run's `nesterov-linalg` is the checked one.
- The hlint restriction of rule 6 with its list of kernel namespaces, and a fixture per namespace.

### M0.7 Notices

- `THIRD-PARTY-NOTICES.md` (empty table, policy text of §22.3), `scripts/check-notices.py`, CI
  step 9.

### M0.8 Corpus runner

- The format of `nesterov/test/corpus/` (a problem file and an expectation: outcome kind,
  objective, iteration count, solver), a runner that is a test suite, and CI step 10 on an empty
  corpus.

### M0.9 Bibliography, licences and data terms

- Check the unmarked entries of §22.2, the licences of §22.3 and the terms of the benchmark sets of
  §17.2 that are cited before M16, against their publishers' pages and repositories; what §22.5
  assigns to M16.1 or to a named later milestone is left to it. Correct §22 and mark what was
  checked; empty §22.5's "not yet checked" paragraph of what this step covers.
- Read [AA00] and [ART03] and correct §3.6 items 1 and 9 where memory was wrong.
- No code.

---

## M1 — kernels

Exit: §16.1 passes; the numeric LDLᵀ is within 2× of QDLDL on the benchmark matrices (§18).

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

- The elimination tree, its postorder, and row and column counts of `L` [DavisBook ch. 4]; `nnz(L)`,
  the flop estimate, and the largest row count, which M2.4's shift needs.
- Properties: row and column counts equal those of a dense symbolic factorization, including on an
  arrow matrix with its dense row last, where the largest are `n` and 2.

### M1.5 Ordering

- Approximate minimum degree [AMD], with dense rows (degree above `max(16, 10√n)`, AMD's default)
  removed first and ordered last (DESIGN §4.2). A port: header and notices row, and SuiteSparse
  AMD's BSD-3-Clause licence text, with its copyright line, in `nesterov-linalg`'s
  `license-files`, since the package's `sdist` does not carry the root
  `THIRD-PARTY-NOTICES.md` (§22.3).
- Test: an arrow matrix with one dense row orders that row last, in time linear in its size.
- Properties: the result is a permutation; fill is no worse than the natural order on a set of
  fixed matrices and within a tolerance of recorded values (golden).

### M1.6 Numeric LDLᵀ

- The up-looking factorization of §4.3 with expected pivot signs, dynamic regularization and a
  count of replaced pivots; in-place refactorization; forward, diagonal and backward solves. A port
  of QDLDL: header and notices row; `nesterov-linalg`'s `license` becomes `BSD-3-Clause AND
  Apache-2.0`, with QDLDL's licence text in `license-files` and its NOTICE file, if it has one, in
  `extra-doc-files` (DESIGN §22.3 item 2); `scripts/check-notices.py` gains that check.
- The inertia mode of §4.3 (D24): wrong-sign or small pivots reported, not replaced, with the
  threshold for "small" an argument, zero for the convexity test. It is a test
  of quasidefiniteness; on `P` alone, shifted and with every sign `+`, it is the convexity test of
  §5.1 (D30, M2.4), never run on a KKT matrix for that purpose. Nonconvex problems use M1.13.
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

### M1.10 Symmetric eigendecomposition and SVD

- Tridiagonalization and implicit QL. Properties: orthogonality and reconstruction to a tolerance,
  including repeated and clustered eigenvalues.
- The SVD of a general square matrix by one-sided Jacobi [GVL §8.6] (DESIGN §4.4), for M5.4's
  Nesterov–Todd scaling and M9.11's `sigmaMax` and `nuclearNorm`. Properties: orthogonality,
  reconstruction, and small singular values of graded matrices to high relative accuracy.

### M1.11 Krylov methods

- Conjugate gradients with a diagonal preconditioner; MINRES; LSQR and LSMR [LSQR, LSMR]; each as a
  state machine with a warm start and a caller-supplied tolerance.
- *(may split)* CG and MINRES first; the two least-squares methods second.

### M1.12 The QDLDL comparison

- `bench/reference/qdldl/`: a small C driver, built only by the benchmark script, that factors the
  same matrices. A script that reports the ratio.
- Profile and tune M1.6 (benchmark first, then ticky-ticky and `perf`, §17.3). Record the ratio in
  §17.1. **Answer D-deferred-1's first trigger** either way.

### M1.13 Symmetric indefinite LDLᵀ with pivoting

- The multifrontal factorization of §4.3 (D28) [DuffReid83, MA57]: `1×1` and `2×2` Bunch–Kaufman
  pivots with a threshold, delayed pivots passed to the parent front, dense fronts through M1.9;
  exact inertia; a workspace per pattern with a delayed-pivot reserve, and in-place refactorization
  while it holds.
- Properties against the dense Bunch–Kaufman reference: inertia equal on random symmetric matrices,
  including KKT matrices with a zero `(2,2)` block under orderings that put a constraint row first;
  solves to a backward-error tolerance.
- Not on M3's path; needed by M16.2 and M18.
- [DuffReid83] and [MA57] checked in M0.9's way before the module header cites them (DESIGN §22.5).
- *(may split)* the factorization and inertia first; the reserve and in-place refactorization
  second.

---

## M2 — problems

Exit: every Maros–Mészáros and Netlib problem loads; the verifier accepts reference solutions and
rejects perturbed ones (§18).

### M2.1 Cones, first set

- `Nesterov.Cone`: the `Cone` sum type, product layout by offsets, and for `Zero`, `NonNeg` and
  `Box`: dimension, dual, projection, distance (§5.3). `Box` is the homogenized cone with `t ≥ 0`
  and infinite sides imposing nothing; properties at `t = 0` and with infinite bounds, where only
  `lᵢ = −∞` and `uᵢ = +∞` occur.
- `Nesterov.Cone.Box.completeDual`, which sets a `Box` block's `z_t` from `z_v` and leaves out
  every infinite side (§5.3); properties that its result is in `K*` whenever `z_v` has the right
  sign on every infinite side, and that it closes the gap at an exact optimum.
- Properties: idempotence, Moreau's identity (§16.1).

### M2.2 The conic problem

- `Problem` with the phantom `space` index, `'Original` or `'Working`, and `enter` from the first to
  the second in `Nesterov.Problem.Original` (§6.5, §15.1; `leave` follows in M2.6); its lazy
  `convex` field, which M2.4 fills; its `offset` and `sense` fields (§5.1)
  and its `structure` field, with `lsq` forming `P` and `q` from `(D, y, c)` (§5.1); `mkProblem` and
  `ProblemError`, the infinite-bound rule with `infinityBound` and the replacements, returned and
  kept in the problem, for `Box` bounds and for single-variable `NonNeg` rows on both sides,
  cone-parameter validation after the rule (`lᵢ < +∞`, `uᵢ > −∞`, `lᵢ ≤ uᵢ`), the constant `t` row
  of `Box`, and the constructors `lp` and `qp`, which write variable bounds as `Box` (§5.1).
- Bound rows and `variableBounds` (§5.1), with a property that `lp`'s bounds are recovered exactly.
  `lp`, `qp` and the readers write `Box` rows with coefficient `−1` and right-hand side `0`, so the
  slack is the bounded quantity; a test fixes the signs with a hand-built `+1` row, whose bounds
  come back negated and swapped (§5.1).
- Tests: a `Box` lower bound of `10²¹` and the same bound as a `NonNeg` row both give
  `ProblemError`; an upper bound of `10²¹` gives `+∞` and a replacement in both forms.

### M2.3 Outcomes

- `Claim`, `Solution`, the two certificates, `Measures`, `Outcome`, `StopReason` with
  `ConvexityUnproved`, `NodeLimit`, `MinimumWidth`, `UnboundedRelaxation` and `Unsupported`,
  `Report` with the problem's replacements, and `Result`, which carries the report beside the
  outcome (§5.4). The data constructors in `Nesterov.Outcome.Internal`; unidirectional pattern
  synonyms for reading defined in and exported from `Nesterov.Outcome`, which imports `.Internal`
  and exports no constructor (§2.6 rule 4, §15.2); a should-not-compile fixture that builds an
  `Outcome` outside `Nesterov.Verify` from what `Nesterov.Outcome` exports; the layering allow-list
  for `.Internal` is `Nesterov.Verify` and `Nesterov.Outcome`, with a `reported` fixture for any
  other importer.

### M2.4 The verifier

- `Nesterov.Verify`: the tests of §6.6 for points and certificates, the presets and their reduced
  tiers (D14). Certificate tests are relative, entry by entry and block by block, and their sums
  compensated (§6.6). `Zero`, `NonNeg` and `Box` `v` rows tested one row at a time; a certificate's
  `NonNeg` rows and one-sided `Box` `v` rows clamped onto `K*` before the tests; then one pass of
  snapping, entries of a failing column or row whose share of `bᵀz` or `qᵀx` is below `ε_inf` (a
  `Box` `v` row's share counted through `z_t`, which is lowered with it; a non-scalar cone block
  zeroed whole when its share is below `ε_inf`; dual snapping also on failing non-scalar blocks;
  primal snapping also on non-scalar blocks that fail their cone test and `Box` blocks that fail
  their `t`-row test, tested after the columns are snapped and whether or not a column failed, with
  `z_t` reset to `completeDual`'s value within the threshold), the threshold `|bᵀz|` or `|qᵀx|`
  frozen before the pass, the `Box` share `ρᵢ` summed over finite sides only, and renormalization,
  the tests applied unchanged to the result, which is reported; a `Box` block's `t`-row inequality
  tested in the units of `bᵀz`, whatever `z_t` the claim carries.
- Tests of snapping (§6.6), on certificates with the small positive entries an interior-point method
  leaves: `x₁ = 1, x₁ = 2, x₂ ≥ 0` (primal); `min −x₂` subject to `x₁ + x₃ = 1, x ≥ 0`, and `min
  ½x₁² − x₂` subject to `x ≥ 0` (dual); a dual certificate with `xⱼ = −10⁻¹⁶` on a bound row; the
  cases of §6.6 that snapping entry by entry would miss: `x₁ = −1` with `x₁ ≥ 0, x₂ ≥ 10` as one
  `Box` block (primal); §6.6's `Box` block with `x₂ ∈ [0, 1]` and `x₃ ≥ 5`, which passes its `t`-row
  test until column `x₃` is snapped (primal). It fails without snapping and passes with it. M2.1 has
  only `Zero`, `NonNeg` and `Box`, so the cases on other cones are written here as fixtures with
  hand-computed certificates and run when their cones land: `min −x₂` subject to `‖x₁ − 2‖₂ ≤ 1, x₂
  ≥ 0` (dual) and the inactive `SecondOrder 2` block with M5.1, `(x₁, 1, −1) ∈ K_exp` with `(x₂, 1,
  2) ∈ K_exp` (primal) with M5.7. A vector that is not a certificate, with a failing column whose
  entries carry the separation (`|bᵢzᵢ|` above the threshold), still fails, and snapping one entry
  of a `SecondOrder` block that carries separation out of `K*` is caught by the block test. Snapping
  is unchanged by the `2⁴⁰` scalings below.
- `Nesterov.Convexity.convexity` (§5.1, D30): diagonal signs, zero rows off the support, and the
  shifted all-`+` inertia-mode LDLᵀ of `P_SS + δ·diag(P_SS)` through M1.6, skipped when `structure`
  holds `leastSquares`; its result kept in the `Problem`'s lazy `convex` field, so it runs at most
  once per problem. `verify` returns `Solved` only when it passes, and `Stopped NotConvex` with the
  point otherwise; the certificates do not call it. Tests: `minimize −½x² + x`, `x ≥ 0` at `(0, 0,
  1)` is `Stopped NotConvex`, though every test of §6.6 holds exactly; `P = [−10⁻⁹]` is rejected; an
  LP (`P = 0`), `P = diag(1, 0)` and a rank-one `DᵀD` of a few rows built without `structure` pass;
  `P` with the diagonal block `10²⁰` beside the block `[[1, 2], [2, 1]]` is rejected, and the
  verdict is unchanged by scaling the variables by powers of two; a zero diagonal entry with a
  nonzero in its row is rejected.
- The shift `δ` of §5.1 from M1.4's largest row count, on the copy scaled by powers of two. Tests:
  on random small sparse `P`, convex and indefinite, the verdict agrees with an exact rational LDLᵀ
  wherever §5.1 fixes it (`P_SS ⪰ 0`, or `λ_min(H) < −2δ`);
  random integer Gram matrices, singular and with badly scaled columns, all pass, with the backward
  error on `H`, recomputed in rationals, below `½δ`; `[[1, 1 + t], [1 + t, 1]]` fails for `t > 2δ`;
  `x · [[1, 1], [1, 1]]` passes for `x` from the smallest subnormal to the largest `Double`; an entry
  that overflows when scaled is `Nonconvex`; a rank-one `DᵀD` of many rows, multiplied out in
  `Double` and found indefinite, gives the error that names `lsq`, and passes through `lsq`.
- The limit `δ ≤ 10⁻⁸` of §5.1, checked from the symbolic analysis before any numeric work, with
  `Unproved (ShiftTooLarge δ)` above it. Tests: §5.1's arrow `P` with `n = 10⁶` and
  `λ_min(P) = −2·10⁻⁴` is `Unproved` at any memory budget, `x = 0` on it is
  `Stopped ConvexityUnproved`, never `Solved`, and no numeric factorization runs; a tridiagonal
  convex `P` of the same size is `Convex`; an arrow `P` over the limit with a negative diagonal entry
  is still `Nonconvex`; `psdMatrix` is `Nothing` on an `Unproved` matrix.
- `squares` (§5.1): `Square`, `psdMatrix` and the abstract `PsdMatrix`, `mkProblem` forming `P` from
  the terms, and the convexity test skipped. Tests: the same rank-one `DᵀD` of many rows passes as a
  `Gram` term, at any memory budget; a negative or `NaN` weight is a `ProblemError`; `psdMatrix` is
  `Nothing` on an indefinite matrix; a should-not-compile fixture that builds a `PsdMatrix` directly.
- `convexityWithin` (§5.1): the predicted size of the factor from the symbolic analysis of M1.4, and
  `Unproved (FactorOverBudget size)` when it is over the budget, which `verify` takes as an
  argument. Tests: with a budget below the factor of a 3D-grid Laplacian `P`, an optimal point is
  `Stopped ConvexityUnproved` with passing `Measures`, and no numeric factorization runs; the same
  point is `Solved` with a larger budget, in either order of evaluation; a negative diagonal entry
  is still `Nonconvex`; certificates are unaffected; `structure` with `leastSquares` is `Solved` at
  any budget.
- `verify` takes a `Claim 'Original` and is the only function that returns an `Outcome` with a
  point or certificate; it builds the outcome from exactly the values it measured, not from solver
  state (§6.6, §3.7, §15.2). `refused :: SetupError -> Outcome` gives the point-free `Refused` for
  a named solver whose `setup` refuses, and for `NonconvexObjective` (§5.1, §5.4).
- Objective values reported with `offset` and in `sense` (§5.1); the gap's scale measured without
  `offset`, with a test that an `offset` of `10¹⁵` leaves every verdict unchanged.
- Tests: hand-computed cases; exact rational recomputation on small problems (§16.2); the two
  `2⁴⁰`-scaled certificates of §6.6 (a row-scaled dual ray, a column-scaled primal certificate)
  accepted, and their unscaled versions accepted with the same verdict; a layering
  fixture for §2.6 rule 4; the hand-checked LP and QP certificates of Primal's `certificates.md`
  (§3.7), its second-order and semidefinite ones run with M5.1 and M5.4;
  `z = (z_t, z_v) = (−1, 0)` on a feasible finite `Box` rejected; a certificate with an inactive
  one-sided `Box` bound `x₂ ≥ 0` snapped without a `NaN`; on `x₁ + x₂ = 1, x₁ + x₂ = 2`, a
  multiplier `−10⁻¹⁶` on an inactive finite `Box` row `x₂ ∈ [0, 1]` accepted after snapping though
  no column fails, and also beside an unrelated column that does fail and is snapped in the same
  pass (and, as a fixture run with M5.1, `(0, −10⁻¹⁶)` on an inactive `SecondOrder 2`
  block); a certificate with a `NonNeg` multiplier of `−10⁻¹⁶` accepted; a violation in one row of a
  `Zero` block not hidden by scaling up another row of that block.

### M2.5 Analysis

- `Nesterov.Analyze`: the pass of §6.1 and the `Warning` type, with the replacements read from the
  `Problem` (§5.1).

### M2.6 The transformation stack and scaling

- The `forward`/`backward` interface of §6.5, and `leave` in `Nesterov.Problem.Original`, which
  takes the list of `Inverse`s and runs every `backward` itself.
- Ruiz equilibration as its first instance (§6.4), with cone-compatible row factors rounded to
  powers of two; a property that the scaled entries equal `rᵢ dⱼ aᵢⱼ` exactly.
- Property: `backward` of an exact solution is an exact solution.
- `structure` carried by scaling (`D`'s columns and `c` scaled by the column factors; `D` and `y`
  by the square root of the objective scalar, and `c` by the scalar, which is an even power of two
  while `structure` is present), by fixed-column removal once M4.2 has it, and dropped by any
  transformation that cannot map it exactly, with the drop in the `Report` (§5.1); a property that
  `mkProblem` of the scaled `structure` gives the scaled `P` and `q` exactly.

### M2.7 MPS and QPS

- `Nesterov.IO.Mps`: free and fixed MPS with ranges, bounds and negative-upper-bound conventions,
  and the QPS quadratic section; the objective row's `RHS` entry read into `offset` and
  `OBJSENSE MAX` into `sense`, with the reader negating `P`, `q` and `offset` (§5.1); a writer;
  round-trip properties, including both.

### M2.8 The oracle form

- `Smooth`, `Composite`, `Simple`, `Eval` with `OutOfDomain`, and `LocalOutcome` with `Order`,
  `LocalSolution` and `InfeasiblePoint` (§5.2, §14.4), its constructors behind
  `Nesterov.Outcome.Internal` as §15.2 requires. Types only; M7 fills them. There is no
  `SmoothOutcome`: `minimize` returns a `LocalOutcome`, because an oracle's convexity cannot be
  checked.
- `Smooth`'s fields are laid out as the unconstrained case of `Nonlinear` (§14.2), so that M16 and
  M18 extend it without a breaking change.

### M2.9 Benchmark data

- `scripts/fetch-benchmarks.sh`, with decompression of `.gz`, `.tar.gz` and `.zip` archives and
  `emps` built from its pinned source for [MeszarosLP] (DESIGN §17.2), and `bench/PINS` with a
  checksum, source and terms per archive (§22.4)
  for Netlib (feasible and infeasible) and Maros–Mészáros; `_data/` gitignored.
- A test, run nightly, that loads every problem and reports its analysis.

### M2.10 The benchmark harness

- `nesterov-bench run`: a set, a solver, settings; JSONL as in §17.3. `nesterov-bench report`:
  failure rates, shifted geometric means, performance profiles.
- `bench/reference/`: the pinned Python harness for Clarabel, OSQP, SCS and HiGHS writing the same
  JSONL, with each result passed through `nesterov-bench verify` (§17.3, §17.4).
- The timing discipline of §17.3: same timer boundaries for every solver, a discarded warm-up,
  nanoseconds stored, tracing off, solvers interleaved in one session.
- The nightly workflow.
- *(may split)* the Haskell harness first; the reference harness and nightly job second.

---

## M3 — interior point, LP and QP

Exit: at least 130 of 138 Maros–Mészáros problems `Solved Full`; every Netlib infeasible problem
returns a verified certificate (§18).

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
- The first `solve`: the convexity test of §5.1 (M2.4) before setup, `Refused NonconvexObjective`
  without a solve when it fails, and a warning in the `Report`, with the reason, when it is
  `Unproved`; scale, run, unscale, verify, and resume with tightened tolerances when only unscaling
  failed (§6.6).
- Tests: infeasible and unbounded problems return verified certificates, including M2.4's LP and
  QP snapping cases solved from scratch, whose certificates keep positive inactive multipliers;
  its `Box` case follows in M3.6, and its cone cases in M5.1 and M5.7.

### M3.5 Regularization and remedies

- Dynamic regularization thresholds and refinement tolerances tuned on the benchmark sets after
  M3.6, since their variable bounds are `Box` rows (§5.1); until then, a first tuning on the
  instances without bounds. The set-back counters of §6.7 for this solver; the local remedies of
  §7.5.

### M3.6 The `Box` cone

- Two-sided rows without doubling `A` (§7.2); `qp` in OSQP's form goes through it.
- M2.4's `Box` snapping case solved from scratch, and M3.5's tuning rerun on the full sets.

### M3.7 Corpus and first campaign

- Netlib and Maros–Mészáros known-answer tests in the nightly job; a first set of corpus cases with
  iteration goldens in CI.
- The `.qplib` converter in `nesterov-bench` (DESIGN §17.2): QPLIB's text format to a `Problem`
  for instances with linear constraints, its objective constant `b₀` and `maximize` read into
  `offset` and `sense` (§5.1), with a test against a hand-written instance and against the
  objective values of QPLIB's `qplib.solu`.
- Netlib's Kennington LPs, [MeszarosLP]'s `stochlp` and `misc` sets and QPLIB's continuous convex
  QPs, read by that converter, in `bench/PINS` (§17.2), each subset fixed before measurement, and
  added to the nightly job.
- The campaign against Clarabel; results and the per-problem failures recorded in §17.1.

### M3.8 Dense columns and normal equations

- Detection of dense columns and the Schur-complement solve [KDA96]; normal equations when the
  symbolic analysis prefers them (§7.3): `Aₙᵀ H⁻¹ Aₙ` with the `Zero` rows kept quasidefinite, and
  `A₀ D⁻¹ A₀ᵀ` when every `NonNeg` and non-`t` `Box` row is a bound row and no variable is free
  (§5.1's `variableBounds`).
- Tests: LPs with equality rows; an LP built by `lp`, whose bounds are `Box` rows, takes the
  classical form; a `qp` with `P = 0` and a multi-variable `Box` block does not.

---

## M4 — robustness

Exit: §16.2 passes; no problem solved at M3 is lost; the failure rate on Maros–Mészáros is no worse
than Clarabel's (§18).

### M4.1 Presolve framework

- The `Reduction` type, the stack, postsolve of primal and dual values (§6.2), and the
  solution-preservation property over random stacks.

### M4.2 Row and column reductions

- Empty rows and columns, fixed variables, singleton rows to bounds, trivial infeasibility and
  unboundedness.
- `structure` carried by fixed-column removal (`y` shifted by `v·D_j`, §5.1), with the property of
  M2.6 that `mkProblem` of the carried `structure` gives the reduced `P` and `q` exactly.

### M4.3 Bounds and duplicates

- Duplicate rows, range tightening, bound tightening and forcing constraints on linear rows, free
  and implied-free column singletons.

### M4.4 Linear dependency

- Removal of dependent equalities by rank-revealing sparse elimination on `[A | b]` [Andersen95];
  inconsistent dependent rows give a certificate. Corpus cases: `x = 2, 2x = 5`, and the presolve
  cases of §3.7 (a negative reduced right-hand side; a certificate valid only for tightened bounds).
- Its kernels in `Nesterov.Presolve.Internal.**`, added to rule 6's list and lint
  fixture (DESIGN §2.6).

### M4.5 Presolve certificates

- Every infeasibility or unboundedness concluded in presolve yields a certificate in the original
  space, verified; on failure, presolve is abandoned for that solve (§6.2).
- [MeszarosLP]'s `infeas` set in `bench/PINS`, with Netlib's infeasible problems, in the nightly
  certificate test.

### M4.6 The dualizer

- Formation of the dual for linear and second-order cones as a transformation, with variable cones
  stripped on both sides, `Box` bound rows split into `NonNeg` variable cones and their multipliers
  eliminated (§6.3); `NonNeg` blocks split row by row, so their bound rows are variable cones and
  their other rows stay; `Zero` rows never variable cones; `SecondOrder` variable cones chosen as
  whole blocks on disjoint variables; free variables' equality rows kept as a `Zero` block; the
  objective constant `b_xᵀD_x⁻¹q_c` carried by the `Inverse`; the choice by symbolic cost; an
  override in `Settings`.
- Tests: never chosen for `m ≫ n` without variable cones; chosen for a standard-form LP with
  `n ≫ m` built by `lp`, read from MPS, and written with `NonNeg` rows, including one `NonNeg`
  block that holds both `A₀x ≤ b₀` and `x ≥ 0`; with presolve off, a one-variable equality
  `x₁ = 2` (a `Zero 1` row with coefficient `1`) survives the round trip; not applied to a problem
  with a multi-variable or empty non-`t` `Box` row; the round-trip property of §6.3 on LPs and
  SOCPs with free variables, overlapping `SecondOrder` and bound-row cones, and nonzero bounds.

### M4.7 Second chance and stalls

- The reduced tier applied to best iterates; `Stalled` with its indication (§5.4, §6.6); set-back
  limits (§6.7).

### M4.8 Fallback

- `Plan` as an ordered list with reasons, executed with warm starts between entries; the
  interior-point fallbacks of §11.3. Tests with the scripted solver of M3.1.

### M4.9 Metamorphic tests and hard generators

- The properties of §16.2 and the generators of §16.3, in the test suite at small sizes and in the
  nightly job at larger ones.

### M4.10 The eliminator

- The general eliminator with fill and pivot guards, off by default. Benchmark with it on.
  **Answer D-deferred-5.**

---

## M5 — cones

Exit: at least 90% `Solved` on the CBLIB and SDPLIB subsets, where a subset is the problems that
Clarabel solves within the time limit, fixed and pinned in M5.3 and M5.5 (§18).

### M5.1 Second-order cone

- Interior tests, the Nesterov–Todd scaling, step length, projection and distance; the KKT block as
  a dense block first.
- The `socp` constructor (§5.1), with a test that it and a hand-built `Problem` give the same
  outcome.
- M2.4's second-order fixtures (the dual case, the inactive block with a `−10⁻¹⁶` entry, Primal's
  second-order certificates), verified as given and solved from scratch.

### M5.2 Sparse expansion

- The diagonal-plus-rank-two expansion of the second-order block in the KKT matrix [ECOS] (from the
  paper; §22.3).

### M5.3 CBF

- `Nesterov.IO.Cbf`: reader and writer for the cones of §5.3, with `OBJSENSE` and `OBJBCOORD` read
  into `sense` and `offset` (§5.1). CBLIB in `bench/PINS`; the subset fixed.
- Primal as an optional reference in `bench/reference/` (§17.4), pinned to a PyPI release.

### M5.4 Semidefinite cone

- Scaled-triangle storage, the Nesterov–Todd scaling from two Cholesky factors and an SVD, step
  length, projection by M1.10.
- The `sdp` constructor in SDPA's standard form (§5.1), which M5.5's reader produces.
- Primal's semidefinite certificates from M2.4's fixtures, verified.

### M5.5 SDPA

- `Nesterov.IO.Sdpa`: the sparse format, through `sdp`. SDPLIB in `bench/PINS`; the subset fixed.
- The SeDuMi converter in `nesterov-bench` (DESIGN §17.2): a MATLAB Level-5 `.mat` reader over
  `zlib`, and the cones `K.f`, `K.l`, `K.q`, `K.r`, `K.s` written into a `Problem` directly, not
  through `sdp`; tests on a hand-written file with every cone kind, compressed and not.
- The infeasible and weakly infeasible SDPs of [LiuPataki18] in `bench/PINS`, read from the
  authors' SeDuMi files by that converter: each weakly infeasible instance
  ends `Stopped (Stalled …)` (§5.4), never `Solved` or a certificate; each strongly infeasible one
  ends with a verified certificate or `Stalled`, never `Solved`.

### M5.6 Chordal decomposition

- Aggregate sparsity pattern, chordal extension, clique tree, clique merging, the decomposed
  problem as a transformation, and completion of the dual on the way back [VA15, COSMO].
- *(may split)* decomposition without merging first; merging and completion second.
- [DIMACS7]'s instances in `bench/PINS`, read by M5.5's SeDuMi converter, including the mixed
  `SecondOrder` and `Psd` ones; Mittelmann's sparse SDP set in `bench/PINS`, and the max-cut and
  Lovász-ϑ SDPs of the [Gset] graphs, generated by `nesterov-bench`; the campaign against Clarabel
  with decomposition on and off.
- Its kernels in `Nesterov.Chordal.Internal.**`, added to rule 6's list and lint
  fixture (DESIGN §2.6).

### M5.7 Exponential cone

- Barrier, gradient and Hessian products; dual scaling; the neighbourhood line search (§7.2);
  projection by a scalar Newton iteration.
- Tests, barrier: the gradient and the Hessian product against finite differences at random
  interior points, including points near each part of the boundary; the Hessian positive definite;
  the identities of a 3-logarithmically homogeneous barrier, `⟨∇f(s), s⟩ = −3` and
  `∇²f(s) s = −∇f(s)`; the central point satisfies `s = −∇f(s)`; the conjugate gradient, which
  has no closed form, inverts the primal one: `−∇f*(−∇f(s)) = s`.
- Tests, projection: a point in the cone is returned unchanged; a point in the polar cone `−K*`
  goes to `0`; a point with `x ≤ 0` and `y ≤ 0` goes to `(x, 0, max(z, 0))`; on random points, the
  Moreau decomposition `v = Π_K(v) + Π_{−K*}(v)` holds with the two parts orthogonal, to rounding.
- Tests, small problems with known outcomes: `min z` with `(1, 1, z) ∈ K` gives `e`; maximum
  entropy over the simplex in `ℝⁿ` gives `log n` at the uniform point; `min z` with
  `(−1, y, z) ∈ K`, whose solution `(−1, 0, 0)` lies on the face `y = 0` where the barrier
  degenerates, ends `Solved` or `Stalled`, never with a wrong value; `min x` with `(x, 1, 1) ∈ K`
  returns a verified unboundedness certificate; `(x, 1, −1) ∈ K` returns a verified infeasibility
  certificate; `(x, 1, 0) ∈ K`, weakly infeasible, ends `Stalled`, never `Solved` or a certificate
  (as M5.5's weakly infeasible SDPs). Every iterate of these solves stays in the interior.
- M2.4's exponential-cone snapping fixture, verified as given and solved from scratch.

### M5.8 Power cones

- `Power` and `GenPower`, as M5.7.
- The example families of [Hypatia] as seeded generators in `nesterov-bench`, ported (header and
  notices row, §22.3), for the nonsymmetric cones and above all `GenPower`, which CBLIB lacks.

### M5.9 Primal–dual scaling

- The scaling and higher-order corrector of [DA22] for the nonsymmetric cones; the dual scaling
  kept as a remedy (§7.5). Compare on CBLIB and M5.8's generated families, and record.

---

## M6 — first-order

Exit: the [OSQPBench] classes at `Low` and `Medium` with a failure rate no worse than OSQP's (§18).

### M6.1 ADMM core

- The iteration of §8.1 with a direct solve, the `ρ` vector, in-solver termination.
- The `t` rows of `Box` blocks stripped inside the solver and `(s_t, z_t)` restored on every claim
  by `completeDual` (§5.3, §8.1), for the iterate, the polished point and certificates; a test on a
  `qp` with nonzero `l` and `u` whose claim passes the verifier's gap and `dist(z, K*)` checks.

### M6.2 Adaptation and infeasibility

- `ρ` adaptation with numeric refactorization in place; infeasibility detection [Banjac19].

### M6.3 Polishing

- Active-set guess, the reduced KKT solve with refinement; the polished point returned beside the
  iterate in the `Claim`, and the choice between them made by the front end after verification
  (§8.1, §2.6 rule 2).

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
  adaptive restarts [PDLP]; `Box` `t` rows stripped and `z_t` restored by `completeDual` (§8.3).

### M6.11 PDHG, completed

- Infeasibility detection, feasibility polishing, and the restarted Halpern variant [cuPDLPx];
  compare the two schemes and keep one as the default.
- The LP relaxations of a MIPLIB 2017 subset in `bench/PINS`, integrality dropped, fixed before
  measurement (§17.2); M13.4 reuses the archive. The campaign against the IPM and HiGHS at scale.

---

## M7 — smooth

Exit: the known-answer suite; the unconstrained set of §17.2, [MGH81] and [Andrei08] at `n = 10³`
and `10⁴`, as pinned in M7.1, solved to gradient tolerance (§18).

### M7.1 Line-search interface

- The state machine of §9.1; backtracking and the exact search for quadratics; a suite of test
  functions with known minimizers, shared by every later step: [MGH81]'s unconstrained problems and
  [Andrei08]'s scalable functions, written as Haskell oracles from the papers. Each [MGH81]
  problem is written as its residual vector `r(x)`, with the scalar oracle `Σ rᵢ(x)²` derived from
  it, so M16's least-squares campaign and M20's [MoreWild09] problems (`Σ |rᵢ(x)|` among them)
  use these oracles and need no edge to each other. Before they are cited, [MGH81] and [Andrei08]
  are checked in M0.9's way (DESIGN §22.5).
- The exit set pinned in `bench/PINS` before any measurement: the problems, their standard starts
  and each gradient tolerance. A problem that SciPy's BFGS and L-BFGS-B in the reference harness
  also fail to solve from its start is listed but not gated. MGH problems meant for trust-region
  or Levenberg–Marquardt methods stay in M16's exit, which is not weakened.

### M7.2 Moré–Thuente

- The strong-Wolfe search of [MoreThuente] as a state machine over M7.1's interface: the
  safeguarded cubic and quadratic interpolation, the interval update and its two stages; the
  constants documented at the setting with their source.
- Tests: the one-dimensional test functions of [MoreThuente], with the published evaluation counts
  compared and the differences recorded; every accepted step satisfies the strong Wolfe conditions,
  checked in exact arithmetic where the function is rational.

### M7.3 Hager–Zhang

- The approximate Wolfe conditions and the switch to them near the minimizer, the bracketing and
  secant² steps of [HagerZhang], as a state machine like M7.2.
- Tests: M7.2's functions; a function on which the Wolfe test fails in rounding near the minimizer
  and the approximate test passes.

### M7.4 Gradient methods and the smooth driver

- Gradient descent, Nesterov acceleration with adaptive restart; termination (§9.3); the drivers
  for the oracle form.
- In `Nesterov.Verify`, the first-order test for `f + g` (§14.4), from which `minimize` builds its
  `LocalOutcome`, for `g = 0` and a box `g`: dual feasibility and the Fenchel–Young gap, which on
  a box are the bound KKT conditions; M7.11 extends it to the other `Simple` terms, each with its
  `g*` and projection onto `dom g*`, and M8.6 adds the simplex and ball projections it needs. Tests:
  the maximum of `10⁹x` on `[0, 10]` is rejected at `High`; `x = 10⁻¹⁶` on `min_{[0,10]} 0.5x`
  is accepted; the box's complementarity is tested directly, against `ε_abs` and the rounding of
  `x̄ᵢ − lᵢ` only, so the maximum `x = 10¹⁰ + 2` of `½(x − 10¹⁰)²` on `[10¹⁰ + 1, 10¹⁰ + 2]` is
  rejected at `High`.
- `OutOfDomain` treated as a failed trial by every line search, and a NaN from a user's oracle read
  as `OutOfDomain` (§5.2), each with a test.

### M7.5 L-BFGS

- The two-loop recursion [LBFGS] with a memory of `m` pairs (the default documented with its
  source), the initial scaling `sᵀy / yᵀy`, and pairs with `sᵀy` not positive skipped and counted as
  set-backs (§6.7); Moré–Thuente by default, Hager–Zhang at tight tolerances (§9.1).
- The iteration allocates nothing; a benchmark and baseline row. Tests: M7.1's functions.

### M7.6 Nonlinear conjugate gradients

- The CG_DESCENT direction of [HagerZhang] with its line search (M7.3) and restarts.
- Tests: on a strictly convex quadratic with the exact search of M7.1, termination in at most `n`
  steps; M7.1's functions.

### M7.7 Newton

- Modified Cholesky for dense Hessians, regularized LDLᵀ (M1.7) for sparse ones.

### M7.8 Newton–CG

- Truncated conjugate gradients on Hessian–vector products [NW ch. 7], with the forcing sequence,
  a stop on negative curvature, and the steepest-descent fallback; backtracking (§9.1).
- Tests: agreement with M7.7 where the Hessian is explicit; the Hessian–vector oracle against
  finite differences.

### M7.9 Newton with equality constraints

- Newton's method for `min f(x)` subject to `Ax = b` with `f` convex (§9.2): first a least-squares
  phase from the start `x₀`, `[[δI, Aᵀ], [A, −I]] [Δx; −r] = [0; b − Ax₀]` through M1.7's
  quasidefinite LDLᵀ with iterative refinement toward `δ = 0`, then feasible-start Newton
  [BV ch. 10] from `x₀ + Δx`, or `Stopped` there if `f` is `OutOfDomain` at it, the KKT step
  through M1.7, and backtracking on `f`. The inertia of each factorization is checked against
  `(n, m, 0)`, and a wrong inertia is a reported failure.
- Internal to `Nesterov.Solver.Smooth`, with no public entry point until M16.2 (§9.2); no import of
  M8.1's solver (§2.6 rule 3).
- Tests, on the internal module: a quadratic is solved in one Newton step after the least-squares
  phase; `Ax = b` holds to rounding after that phase; an inconsistent `Ax = b`, including the
  rank-deficient `x = 1, x = 2`, ends at the least-squares point, where `Aᵀ(Ax − b) = 0` to
  rounding, without entering the Newton phase; a feasible `x₀` is kept by that phase; the inertia
  `(n, m, 0)` holds for `m < n`, `m > n` and rank-deficient `A`; a nonconvex `f` gives the inertia
  failure.

### M7.10 L-BFGS-B

- The compact limited-memory representation, the generalized Cauchy point by breakpoints, subspace
  minimization and the projected line search of [LBFGSB], written from the paper; termination on
  the projected gradient (§9.3).
- Tests: bound-constrained versions of M7.1's functions with bounds active at the solution; points
  never leave the box; agreement with SciPy's L-BFGS-B in the reference harness on M7's set.
- Needed by §14.10's rule 5 and by M20.8's hyperparameter fit.

### M7.11 Proximal operators

- The library of §9.4, each with the test `prox` = argmin by a generic solver (M3) at random points;
  the simplex and ball projections from M8.6.
- With each term, its conjugate `g*` and the projection onto `dom g*`, in closed form or, for the
  cone indicators, through §5.3's projections; `Nesterov.Verify`'s first-order test for `f + g`
  (§14.4) extended from M7.4's box to every `Simple` term, the gap's three terms taken in the
  term's centred coordinates (`y = x̄ − c` for a translated term). Tests, for each term: the term
  translated by `c = 10¹⁰` gives the same verdict as untranslated, at points whose
  translation is exact in `Double`; a point that is
  not stationary fails; for the simplex and the `ℓ₁`, `ℓ∞` and `ℓ₂` balls, the gap tested as the
  sum of nonnegative products of §14.4, each against `ε_abs` and its rounding (measured by the terms
  its differences subtract, with a test that a minimizer whose `v` of size `10⁹` is off by one ulp
  passes), so the vertex
  `(1, 0, 0)` of `Δ₃` under `f = (−10⁹ + 0.5)x₁ − 10⁹x₂` and the point at angle `10⁻⁴` on the
  `ℓ₂` ball of radius `10¹⁰` under `f = −x₁` are rejected at `High`; a point within rounding of a
  minimizer at a kink or on the boundary of `dom g` passes (`x = 10⁻¹⁵` on `½(x − 0.5)² + |x|`).

### M7.12 Proximal gradient and FISTA

- Proximal gradient and FISTA with backtracking and adaptive restart [FISTA, Restart] over M7.11's
  operators (§9.4).
- The [LIBSVM] loader in `nesterov-bench` and its datasets in `bench/PINS` (§17.2), each dataset's
  terms checked in M0.9's way and recorded beside its pin before it is fetched (§22.4, §22.5),
  shared with M8.4 (whichever lands first adds them); ℓ₁-regularized logistic and Huber regression
  on them against the interior-point method on the same models: Huber from M3, logistic from M5.7,
  whose `Exponential` cone its loss needs.

---

## M8 — specialized

Exit: each beats the general solver on its structure in the benchmarks (§18).

### M8.1 Linear solve

- Unconstrained and equality-constrained QPs by one refined KKT solve, with detection of
  unboundedness and inconsistency as certificates.

### M8.2 Least squares

- Sparse least squares on `(D, y)` from the `Problem`'s `structure` (DESIGN §5.1), through the
  quasidefinite augmented system (M1.6) or the normal equations, or M1.9's dense QR when `D` is
  small and dense, chosen by symbolic cost and by `D`'s estimated condition (no sparse QR,
  DESIGN §10.3); LSMR for operators; equality constraints and a Tikhonov term; `c = 0`, which rule 3
  of §11.3 guarantees (a `c ≠ 0` claim is refused, never solved as `c = 0`: naming the solver on
  one gives `Refused`, §5.4, with a test). In
  `Nesterov.Solver.LeastSquares.**`, which M8.3 and M8.4 share (DESIGN §2.6 rule 3).

### M8.3 Nonnegative least squares

- The active-set method of [LawsonHanson], with the least-squares subproblems through M8.2,
  updated as the passive set changes; the result verified as a QP outcome (§6.6); `c = 0`, as for
  M8.2 (a `c ≠ 0` claim, which only a solver the user names can bring, is refused).
- Tests: agreement with M3 on random problems, including degenerate ones with zero and duplicate
  columns; the benchmark row of M8.7.

### M8.4 Lasso and elastic net

- Coordinate descent with active-set cycling and screening [Glmnet]; a regularization path. A pure
  lasso with `c ≠ 0` is refused, as in M8.2; an elastic net takes any `c` on the variables its
  `λ₂` covers, and one with `cⱼ ≠ 0` on an
  uncovered variable is refused (§11.3, rule 3).
- Paths on the [LIBSVM] regression datasets (M7.12), against M3 at sampled values of the penalty.
- Its kernels in `Nesterov.Solver.LeastSquares.Internal.**`, inside the namespace it shares with M8.2
  (DESIGN §2.6 rule 3), added to rule 6's list and lint fixture.

### M8.5 Dual active set

- [GoldfarbIdnani] for small dense strictly convex QPs with factor updates [DAQP]; warm start from
  an active set.
- Its kernels in `Nesterov.Solver.ActiveSet.Internal.**`, added to rule 6's list and lint
  fixture (DESIGN §2.6).

### M8.6 Scalar problems and projections

- Brent's method and golden section; projections onto the simplex and norm balls, in
  `Nesterov.Simple.**` beside the proximal operators of M7.11, outside the solvers, so that
  `Nesterov.Verify` can project onto `dom g` for the first-order test of §14.4 (DESIGN §2.6 rules
  3 and 4).

### M8.7 Benchmarks

- For each of M8.1–M8.5, a benchmark against the interior-point method on its structure, with the
  crossover sizes recorded for M10.4.
- [OSQPBench]'s parametric control (MPC) problems, solved in sequence with warm starts by M8.5,
  against the interior-point method and OSQP; M10.5 reruns them through sessions. (The Online QP
  Benchmark Collection was meant for this, but it is no longer served; §22.5.)

---

## M9 — the modelling language

Exit: §16.5 passes; the continuous [CVXPYBench] problems match CVXPY's objective values (§18).

### M9.1 Indices and the rules

- The kinds, `Comp`, `CompSign` (a `'Zero` sign gives `'Constant` on a convex or concave
  argument, §12.2; a fixture that a helper polymorphic in the sign of an affine argument compiles),
  `Plus`, `Flip`, the sign families, `IsConvex`/`IsConcave`/`IsAffine`; `Expr` and `Data` over a
  hashed `Term`; `Shape`; the `Internal` module and its layering fixture (§12.2).
- The untyped `Term` is `Nesterov.Expr` in `nesterov` from the start (D27), with no dependency on
  `linear`; a layering fixture that `nesterov` imports nothing from `nesterov-model`.
- `scripts/check-dcp-rejects.sh`, CI step 4, and the first rejected fixtures (§16.5). The prototype
  of §12.2 is the starting point.

### M9.2 Error placement

- A `Valid` constraint on each atom's result so that the error is reported at the atom; the texts
  of every `TypeError`, each with a fixture.

### M9.3 Vector operators

- `Nesterov.DCP.Linear`: the vector and metric rows of §12.5's table, with `linear`'s fixities, and
  `distance` and `qd` as `norm` and `quadrance` of a difference; `constant`, the `Data`
  constructors, rejecting non-finite values, and `lit` and `litR` (§12.4).
- A should-not-compile fixture: `qd (square t) (constant (lit @1))`, which is `(t² − 1)²`.

### M9.4 Matrix operators and shapes

- The matrix rows of the table; `pack` and `unpack`; shapes sized at run time; sparse `Data`.

### M9.5 Models

- `Model`, variables, constraints, `Dual`, `Query` with its `Duals` index, `minimize` and
  `maximize`, the rank-2 `solveModel` signature and `ModelOutcome` with `Invalid` (§12.4, §12.6),
  with canonicalization stubbed.

### M9.6 Canonicalization, linear

- The canonicalizer with memoization on term hashes, as `Nesterov.Expr.Canon` in `nesterov` over the
  untyped term (D27); affine atoms and the `NonNeg` atoms of §12.3; the objective's constant into
  `offset` and `maximize` into `sense` (§5.1, §12.6), with a test that `maximize (5 − x)` on
  `x ≥ 1` reports `4`; `solveModel` end to end on LPs.
- The `Problem` built with `infinityBound = ∞` (§12.4); a test that a model bound of `10²¹` stays a
  bound and that `dual` reads the right row after it.

### M9.7 Quadratic and second-order atoms

- Quadratic forms kept in `P` (D1); the `SecondOrder` atoms; the `structure` field filled for a
  sum of squares, with `(D, y)` never multiplied out first, and for ℓ₁ and elastic-net terms
  (§5.1, §12.6).
- Any other quadratic objective passed as `squares`, one `Gram` or `Weighted` term for each form kept
  in `P` (§5.1, §12.6), with a test that `quadrance (d₁ !* x ^-^ constant y₁) ^+^ quadrance (d₂ !* x
  ^-^ constant y₂)`, each `d` with thousands of rows and proportional columns, is `Solved`, not
  `Refused`.

### M9.8 Exponential and power atoms

- The atoms of §12.3's `Exponential` and `Power` rows, each with its curvature, sign and
  monotonicity, canonicalized to M5.7's and M5.8's cones; `GenPower` where `pnorm` or a weighted
  geometric mean needs it.
- Tests: each atom against CVXPY's canonicalization of the same model, through the reference
  harness; M9.11's tests extended to them when M9.11 lands.

### M9.9 Semidefinite atoms and constraints

- `psdVar`, `(≽)` on the symmetric part (§12.6), and the `Psd` atoms of §12.3, canonicalized to
  M5.4's scaled upper triangle; `logDet` also uses the exponential cone; symmetric data checked when
  the model is built (§12.4).
- Tests: as M9.8; the semidefinite problems of [CVXPYBench] for M9.13.

### M9.10 The dynamic interface

- `Nesterov.Expr.Convexity.check` over the bare term in `nesterov` (D27), and `DExpr`, `check`,
  `DcpError` as its typed wrapper (§12.8); the exhaustive agreement test between the type families
  and `check` (§16.5).

### M9.11 Atoms are what they claim

- The numerical convexity, sign and monotonicity tests for every atom, and the
  `minimize atom(x) subject to x = x₀` test.

### M9.12 Parameters

- `Param`, `Params`, `compile`, `resolveWith` over sessions with the signatures of §12.7 (needs
  M10.5: `Nesterov.DCP` reaches solvers only through the front end's sessions, §2.6 rule 3);
  should-not-compile fixtures for a `Param` or `Compiled` escaping its region, and for a `Param`
  given to `^/`, `psd` or `lerp`.
- `parameter` with `KnownSign`; the DPP check in `compile` (§12.7, D29): `NotDpp` for `p₁ *^ (p₂ *^
  x)`, `p₁ *^ param p₂` and `minimize (negated (exp (param p)))`, the value-level DCP check rerun
  with parameters that entered through `param` read as `'Affine` and coefficient parameters as
  constants of their declared sign, and no error for `p *^ x`, `p *^ norm x` with `p` `'NonNeg`,
  `sumSquares (d !* x - param y)`, `max x (param p) <=. 1` and `exp (param p) <=. x`, whose
  parameter-only arguments get an auxiliary column `u = p`; `w *^ quadrance (d !* x ^-^ constant y)`
  re-solved for several `w`, including `w = 0`, with `P`'s pattern unchanged and no convexity test,
  also when `d` has thousands of rows and proportional columns; a quadratic form whose `D` holds a
  parameter canonicalized through `t = Dx − y` with `P = I` on `t` (§12.7), so `sumSquares (p *^ x)`
  re-solves correctly for several `p`; the objective's constant recomputed by `resolveWith`;
  `resolveWith`'s `ParamError` for a `NaN`, an infinity and a negative value given to a `'NonNeg`
  parameter, with nothing solved.
- The affine parameter map as `Nesterov.Expr.Param` over the untyped term, parameters as numbered
  leaves (D27), so that M19.2 can use it without the typed layer. `compile` is deterministic
  (§12.7), with a test that compiling one model twice gives bit-identical maps.

### M9.13 The CVXPY benchmark problems

- The ten continuous problems of [CVXPYBench] written in this language, with objective values
  compared to CVXPY's from the reference harness; a compile-time benchmark of a hundred-constraint
  model (§19.4).

---

## M10 — front end

Exit: automatic selection is within 10% of the best single solver's shifted geometric mean on every
set (§18).

### M10.1 Classification

- Class, structure and size from the analysis and the symbolic factorization (§11.1).

### M10.2 Capabilities

- The table of §11.2 as data, and the test that exercises each claim.

### M10.3 Selection

- `plan` with the rules of §11.3, reasons, `explain`; the golden table of plans (§16.4), with rows
  for rule 3's guards: constrained least squares, NNLS with `c ≠ 0`, a lasso with `c ≠ 0` and a
  constrained lasso each fall through to the general rules, keeping `structure`, and an
  equality-only least-squares problem with `c ≠ 0` goes to rule 2's linear solve.
- A test that a QP sent to rule 9 with a convexity factorization over the budget runs indirect ADMM,
  ends `Stopped ConvexityUnproved` and starts no fallback (§5.1, §11.3).

### M10.4 Thresholds

- Tune every constant of §11.3 from the campaigns of M3.7, M6.6 and M8.7; record each with its
  benchmark; remove "estimate" from §11.3.

### M10.5 Sessions

- `withSession`, `withSessionIO`, `update`, `updateIO`, `resolve`, `resolveIO` across the
  interior-point, ADMM and splitting solvers (§11.4); `update` keeps dimensions and patterns.
- No presolve and no dualizer in a session, and `structure` but for `squares` dropped when it
  starts, an elastic net's `λ₂` kept as a term of its own; its plan skips rules 2, 3, 5 and 8, whose
  solvers have no session (§11.3), with a test that a small dense QP session with a warm start, and
  an LP session over the memory budget, each get a solver that has one; `update` mapped through the
  scaling with its factors fixed (§11.4); the test of §11.4 that an update invalidating a reduction
  presolve would have made still verifies. `update` refills the problem's `convex` field (§5.1) only
  when it changes `P`, with a test that a `resolve` after an update of `q` alone runs no convexity
  factorization.
- A nonconvex `P` is a `SetupError` from `withSession` and an `UpdateError` from `update` (§5.1), with
  a test that `resolve` after the failed `update` gives the outcome from before it.
- `squares` kept in a session, and an `Update` of its weights (§11.4), with tests that it runs no
  convexity factorization, gives the outcome of a new problem with those weights, also for an
  elastic net, and is an `UpdateError` for a negative weight.
- `maximizing :: Update -> Update` (§11.4), which negates `P`, `q` and `offset` and nothing else.
  Tests: a session on an `OBJSENSE MAX` file, updated through `maximizing` with new `q` and `offset`,
  gives the outcome and objective value of the file rewritten with those coefficients; `maximizing`
  applied twice changes nothing; an update of `b`, `A` and bounds alone is unchanged by it.

### M10.6 The oracle form

- Selection among the methods of §9 by dimension, available derivatives and the `Simple` term.

### M10.7 Campaign

- Automatic selection against each single solver on every set; the exit measurement.

---

## M11 — simplex

Exit: the Netlib feasible set solved to a basic solution; crossover from the interior-point
solution on all of it (§18).

### M11.1 Sparse LU

- Markowitz pivoting with a threshold; forward and backward transformations with sparse right-hand
  sides.

### M11.2 Updates

- Forrest–Tomlin updates and the refactorization triggers.

### M11.3 Dual simplex, phase two

- Bounded variables, with `l ≤ x ≤ u` recovered from the bound rows by §5.1's `variableBounds`;
  every other row becomes a simplex row with a bounded logical variable whose bounds come from its
  cone (`Zero`: fixed; `NonNeg`: one side; `Box`: both). There is no `t` row; claims get `z_t`
  from `completeDual` (§5.3). The simplex takes optional extra bound vectors, intersected with
  these, through which branch and cut (M13) passes a `MixedProblem`'s `lower` and `upper` (§13.2);
  `Nesterov.Solver.Simplex` never sees a `MixedProblem` (§2.6 rule 2).
- The two-pass ratio test with bound flipping, basis bookkeeping.
- Tests: an LP built by `lp` and the same LP written with `NonNeg` bound rows give the same basis
  and solution.

### M11.4 Phase one and the starting basis

- A dual phase one; a crash basis.

### M11.5 Pricing and degeneracy

- Dual steepest edge [ForrestGoldfarb]; cost perturbation and its removal; the set-backs of §6.7.

### M11.6 Warm starts

- Start from a given basis; `SimplexSession` with `addRows` and `changeBounds`, and re-solve
  (§13.6's requirement).

### M11.7 Crossover

- From an interior solution to a basis and a simplex clean-up [AY96]; rule 4 of §11.3.

### M11.8 Campaign

- Netlib, [MeszarosLP]'s sets (M3.7), the MIPLIB LP relaxations (M6.11) and Mittelmann's LP sets
  against HiGHS.

---

## M12 — release

Exit: §17.1's release targets met, or the gap explained in DESIGN.md (§18).

### M12.1 The full campaign

- Every set of §17.2 against every reference solver, on stated hardware; the report committed
  under `bench/results/`.

### M12.2 Hardening

- One PR per failure class found in M12.1, each adding corpus cases. This step repeats until the
  failure rates meet §17.1 or the remainder is explained.

### M12.3 Results for [CVXPYBench]

- A converter from this harness's JSONL to that repository's layout, written after reading its
  contribution guide.

### M12.4 Documentation

- A tutorial per entry point (raw problems, the modelling language, smooth problems), as doctested
  Haddock; a page mapping each solver to the papers to cite (§22.3 item 5).

### M12.5 Packaging

- **Answer D-deferred-2.** `cabal check` clean, `tested-with`, bounds, source distributions built
  and tested in CI.
- Licence metadata (DESIGN §22.3 item 2): `nesterov-linalg`'s compound `license`, its
  `license-files` and any upstream NOTICE, checked by `cabal check` and `scripts/check-notices.py`;
  the same check for every published package whose source distribution, library or test suite,
  holds a ported file. `nesterov-bench`, not published, needs only the headers and notices rows
  (DESIGN §22.3 item 2).
- `nesterov-blackbox` is not uploaded at releases 0.1 or 0.2. It is a stub until M20.1, and an empty
  package on Hackage would reserve the name with nothing behind it. It stays in `cabal.project` and
  CI; the release scripts upload an explicit list of packages, and it joins the list at M21.3.

### M12.6 Release 0.1

- Changelog, tags, Hackage candidates, then the release, of every published package except
  `nesterov-blackbox` (M12.5).

---

## M13 — MILP and MIQP

Exit: the MILP and MIQP corpus of §13.9 at its known optima; on the MIPLIB subset, a solved count no
worse than half of HiGHS's (§18).

### M13.1 The mixed problem

- `MixedProblem`, `VarKind`, `Sos`, `mkMixedProblem` (§13.2); `MixedOutcome` and `Exhausted` with
  its `Rigour` (§13.3), constructors in `Nesterov.Outcome.Internal`; `unsolved`. Types and
  validation only.
- [Meyer74] checked in M0.9's way before §13.3's `Unbounded` rule is cited in code (DESIGN §22.5).

### M13.2 The incumbent verifier

- In `Nesterov.Verify`: rounding with the integrality tolerance, then rows, cones and
  `MixedProblem`'s variable bounds at the preset (`x = 0` passing for a semi-continuous variable),
  and SOS and semi-continuous conditions exactly (§13.3). Disjunctions follow in M14.3.
- The exact check behind `Unbounded`: the ray rounded to rationals and checked in rational
  arithmetic, rows and the bounds' recession cone both, and refused for problems with SOS sets,
  semi-continuous variables or disjunctions (§13.3).
- Tests: the hand-built points of §13.9; no `Unbounded` for `min −x₁ − x₂` with `x₁ = x₂ ≥ 0` and
  `SOS1(x₁, x₂)`, nor for the integer system `x₁ = 2x₂`, `x₁ = (2 + 10⁻⁹)x₂` with incumbent `0`,
  nor for `min −x` over a binary `x` with no rows and the ray `d = (1)`; an incumbent that
  satisfies every row but violates a variable bound is rejected.

### M13.3 Safe bounds

- `Nesterov.LinAlg.Interval`: outward-rounded sums, products and dot products by one-ulp widening of
  correctly rounded operations (§13.3); M17.2 builds on it.
- The dual bound of [NeumaierShcherbina04] for a dual point with a measured residual and finite
  variable bounds, computed with outward rounding (§13.3): the linear terms here; the quadratic
  terms in M13.10; the conic correction, `NonNeg` clamped and every other block penalized by
  `d̄_b · sup ‖s_b‖₂` over interval slack bounds, needed here for `Box` blocks and for every cone
  from M14; `d̄_b` from a point proved in `K_b*` by outward-rounded evaluation, here for `Box` and
  `SecondOrder`, with `Psd` in M14.1 and the nonsymmetric cones in M17.2, and `WithinTolerance`
  until then; terms with a zero factor left out;
  the fallback to a verified dual objective, marked `WithinTolerance`; `Bound` with its rigour.
- `verifyMixed` in `Nesterov.Verify`: the search log's checks of §13.3, with the rigour of `Bound`
  and `Exhausted` as the weakest they rest on; the rigour of a certificate closure by interval
  evaluation over the node's box (§13.3); the incumbent's value and `Bound` reported with `offset`
  and in `sense`, with a test that a maximization with an `offset` gives an upper bound and the
  same gap as its negation; the absolute and relative gaps of §13.3, measured without `offset`, with
  tests that an `offset` of `10⁹` and one that cancels the optimum leave the gaps and the verdict
  unchanged, and that an incumbent of zero gives a relative gap of `0` or `∞`. Tests: a log that
  closes the root of §13.3's near-singular example on `z = (1, −1)` gives `Infeasible` with
  `WithinTolerance`, never `Safe`; a certificate on a bounded node whose interval check succeeds
  closes it `Safe`; a log with one leaf pruned on the fallback gives `Optimal` with a
  `WithinTolerance` bound; an `Infeasible` log with a bound-pruned leaf, and a log with a leaf bound
  better than the incumbent, are rejected.
- Property: never above the exact rational optimum of random bounded LPs, with the dual perturbed,
  including LPs built so that round-to-nearest evaluation of the bound would exceed the optimum.
- Property, for the conic correction: never above the optimum of random small problems with
  `SecondOrder` and `Box` blocks whose dual points are pushed outside `K*`; and a `SecondOrder`
  block with `z̃ = (0, 1)`, where adding `d̄` times the identity element would overestimate, stays
  below. A test that an `Exponential` block with `z̃_b ≠ 0` makes the bound `WithinTolerance`.

### M13.4 MPS integrality

- `MARKER INTORG`, the `BV`, `LI`, `UI` and `SC` bounds, and the `SOS` section in
  `Nesterov.IO.Mps`; round trips. The small MIPLIB instances and the MIPLIB subset in `bench/PINS`,
  with the subset fixed before any measurement (§13.9).

### M13.5 The search

- `Nesterov.Mixed.Search`: nodes as bound changes plus a warm start, `step` as one node, best-bound
  selection with plunging, node-limit and time-limit stops, `Report` (§13.5); the gap stop uses
  §13.3's gaps, without `offset`, through the same function as `verifyMixed`.
- Most-fractional branching as a placeholder; pruning on M13.3's bounds, recording each bound's
  rigour in the log; incumbent polishing; the outcome built by `verifyMixed`.
- Tests: the brute-force property of §13.9 on random binary problems; node counts as goldens.

### M13.6 Integer presolve

- The root reductions of §13.4 and the clique table; each reduction's inverse for points.
- Metamorphic: presolve on and off give the same outcome kind and objective.

### M13.7 Branching

- Reliability pseudo-costs initialized by strong branching [AchterbergKochMartin05]; SOS branching
  [BealeTomlin70]; semi-continuous branching.

### M13.8 Cuts

- Gomory mixed-integer [Gomory60], MIR [MarchandWolsey01], knapsack cover, clique, implied bound;
  the safety checks of §13.5; separation rounds at the root.
- *(may split)* Gomory and MIR first; covers, cliques and implied bounds second.

### M13.9 Heuristics

- Rounding, diving, the feasibility pump [FGL05], RINS [DRL05]; work limits.
- `Nesterov.Random` in `nesterov`: the seeded `splitmix` generator in settings (D21), which the
  heuristics are the first to use; M18.9, M19.2 and M20 draw from it.

### M13.10 MIQP

- The active set (§10.1), set up per node and warm-started from the parent's active set since it
  has no session, and the interior-point method, as node solvers; `plan`'s node-solver choice
  (§13.6); the node problem's `Box` block over every integer or boundable variable, added when the
  search starts (§13.2), its `l` and `u` changed at each node through M10.5's `update`, which
  M13.11 wraps as `changeBounds`.
- The quadratic terms' factorization below shares its support and LDLᵀ code with M2.4's
  `Nesterov.Convexity`, with a uniform shift `δI` in place of the relative one and the
  outward-rounded bound `η` added.
- The quadratic terms of the safe bound (§13.3): `P_SS ⪰ −εI` on the support `S` of `P` proved once
  per problem by a Cholesky factorization of `P_SS + δI` with an outward-rounded bound `η` on its
  backward error, and `ε = δ + η`; the dual base `−½x̃ᵀPx̃ − bᵀz̃`, the residual `Px̃ + Aᵀz̃ + q`,
  and the `½ε` term over the box, on the columns of `S` only; `WithinTolerance` when the
  factorization fails. A property on random near-singular `P`: whenever the proof succeeds, `P + εI`
  is positive semidefinite, checked by an exact rational LDLᵀ.
- Tests: `min ½x² − x` over `x ∈ [1, 1]` gives a `Safe` bound equal to `−0.5` up to rounding;
  `min ½x₁² + x₂` with `x₁ ∈ [−1, 1]`, `x₂ ∈ [−10¹⁰, 10¹⁰]` and `x₂ ≥ x₁ − 1` gives a `Safe`
  bound within `10⁻⁶` of `−1.5`, which fails if the `½ε` term is not restricted to `S` (it would
  add about `ε·10²⁰/2`); the same problem with `x₂` free gives a finite `WithinTolerance` bound
  through the free-variable fallback; the
  brute-force property of §13.9 on random convex MIQPs, with the bound never above the optimum; a
  nonconvex `P` is `unsolved` with a reason that says so, before the first node (§13.1).
- The convex MIQP instances of QPLIB in `bench/PINS`, read by M3.7's `.qplib` converter, extended
  here to integer and binary variables into a `MixedProblem` (DESIGN §17.2).

### M13.11 Front end and settings

- `MixedSettings` with the defaults of §13.6, each checked against its source; `plan`'s rule for
  integer structure; `changeBounds` on every session, changing only an existing `Box` block's
  `l` and `u` or the simplex's variable bounds, with an `UpdateError` test for a variable with no
  such row, and `SimplexSession`'s `addRows` (M11.6) used by the search.

### M13.12 Campaign

- The corpus of §13.9 and the MIPLIB subset against HiGHS and SCIP, with every reference incumbent
  verified. **Answer D-deferred-11** if its trigger fires.

---

## M14 — mixed-integer conic

Exit: on the CBLIB mixed-integer subset, a solved count no worse than Pajarito's; the [CVXPYBench]
MIP problems match (§18).

### M14.1 Branch and bound over the interior-point method

- The interior-point method as a node solver for conic relaxations, with infeasible nodes closed by
  its certificates [Bonmin08].
- `d̄_b` for `Psd` blocks (§13.3): the projection `ỹ` of `z̃_b`, and `ỹ + (δ + η)I` proved positive
  semidefinite by a Cholesky with M13.10's backward-error bound, `δ` above `η` and the projection's
  rounding. Property: the M13.3 conic-correction property with `Psd` blocks, including dual blocks
  pushed outside `Psd` by `O(1)`, whose bound must come from the correction, not from
  `WithinTolerance`.

### M14.2 Outer approximation

- The MILP master over M13's search; `K*` cuts from the fixed-integer subproblem's dual or
  certificate [Pajarito]; disaggregated second-order cones [LYBV16]; the choice and the fallback
  between M14.1 and M14.2 in `plan` (§13.5).
- CBF `INT` in `Nesterov.IO.Cbf`; the CBLIB mixed-integer subset fixed in `bench/PINS`.

### M14.3 Disjunctions

- `Disjunction` in `MixedProblem`; branching on disjuncts; big-M from bounds under the limit; the
  perspective hull [Balas79, CeriaSoares99]; the verifier's disjunction check, at the preset.
- Branching only when a disjunct's variable has an infinite bound (§13.4); a child node adds its
  disjunct's rows, cones and auxiliary variables and rebuilds the node solver's session.
- Tests: the three treatments give the same outcome on small bounded disjunctive problems; an
  unbounded one is branched on.

### M14.4 `MixedModel`

- `intVar`, `boolVar` with its `Binary` handle and `unpackBinary`, `semiCont`, `semiInt`, `sosVar`,
  `sos1`, `sos2`, `disjunction`, `implies` on a `Binary` only, `liftModel`; a disjunction holding
  a nonlinear atom is branched on until M17.2's interval evaluation bounds its auxiliary variables
  (§13.7), with a test that `disjunction [norm x <=. 1, norm (x ^-^ c) <=. 1]` over an unbounded `x`
  reaches the known optimum; `solveMixed` with `Query 'NoDuals`, `MixedModelOutcome` (§13.7) with
  `Invalid`, with should-not-compile fixtures for integer constructs in `Model`, for `dual` in
  `MixedModel`, and for `dual` on a handle lifted by `liftModel` (§12.6, §15.11).
- `compileMixed` and `resolveMixedWith` (§13.7), with the DPP and assignment checks of M9.12 and the
  value-dependent reductions of §13.4 and Big-M turned off; a test that a parametrized disjunction
  is never Big-M, that one whose auxiliary bounds depend on a parameter is branched on, and that
  coefficient tightening does not run; a test that a previous incumbent infeasible under new values
  is not reported, and that no bound, cut or changed bound from the previous search survives in the
  node solvers' sessions.

### M14.5 Campaign

- CBLIB mixed-integer against Pajarito and Primal; the [CVXPYBench] MIP problems against CVXPY's
  references.

---

## M15 — release 0.2

Exit: §13.9's sets reported against every reference (§18).

### M15.1 The mixed-integer campaign

- Every set of §13.9 against every reference, on stated hardware; the report under
  `bench/results/`.

### M15.2 Hardening

- One PR per failure class found in M15.1, each adding corpus cases, as M12.2.

### M15.3 Documentation and release

- A tutorial for mixed-integer models; the citation page extended to §13's sources; changelog,
  Hackage candidates, then the release, still without `nesterov-blackbox` (M12.5).

---

## M16 — trust region and nonlinear least squares

Exit: every Moré–Garbow–Hillstrom problem to gradient tolerance from its standard start; every NIST
StRD nonlinear regression problem from both starts with at least as many correct digits as MINPACK
(§18). Starts after release 0.2 (D18).

### M16.1 Bibliography, licences and data terms for §14

- M0.9's procedure for everything §22.5 lists as added on 2026-12-09 or 2026-12-10: the "Nonconvex
  optimization" entries of §22.2, the software rows of §22.3 from Ipopt to LassoBench, the terms of
  §14.12's sets and of §17.2's [DIMACS1] row, and the statements of §3.8 about other systems.
  Correct and mark them. Name and check the source of §14.12's engineering design problems, and
  [BAL]'s data terms. It runs first after release 0.2: M17, M18, M19.3–M19.5 and M20 wait for it,
  because their code cites what it checks. Drop any set whose terms forbid fetching it for
  benchmarks (§22.4).
- Decide the CUTE subset's source (§14.12's format notes): a pinned one-time `.nl` translation of
  [VanderbeiAMPL], if its terms allow it, or [CUTEst]'s SIF problems with a SIF reader in M17.6;
  the decision is recorded here, so M17.6's scope is fixed before it starts.
- No code.

### M16.2 Local outcomes and the KKT verifier

- `LocalOutcome` and its first-order test for `f + g` exist from M2.8 and M7; here the KKT tests
  for rows and bounds and the second-order test are added (§14.4), and `Nonlinear`'s `sense`, in
  which `LocalSolution`'s objective value is reported (§14.2, §14.4).
- In `Nesterov.Verify`: the first-order KKT tests at the presets, and the sufficient second-order
  test by the inertia of the unregularized KKT matrix over the equalities and strongly active
  inequalities through M1.13, required to be exactly `(n, m_A, 0)`; a weakly active inequality
  gives `FirstOrder` (§14.4).
- `Critical` is declared in `Order` here; its check is M19.2's, since it needs M9.12 and M17's
  derivatives, which would tie M16 to M17.
- `Nonlinear`'s `structure` field (§14.2), declaring linear rows `(A, b)` and a convex `f`;
  `mkNonlinear` checks declared rows against the oracle at the start point. `minimizeLocal` on a
  `Nonlinear` that declares both, has a `hessian`, has only equality rows and has no finite
  variable bounds uses M7.9's method (§9.2); tests that its result passes the row KKT tests, that
  an inconsistent `Ax = b` is `LocallyInfeasible`, that the same rows with a finite bound or
  without the declarations are refused with `Unsupported` naming the missing condition (M18.8
  replaces that refusal by routing to the local NLP solvers, with a test), and that a nonconvex
  `f` declared convex is a reported failure. `minimizeLocal` is defined here; M18.8 extends it.
- Tests: the hand-built points of §14.12, including a saddle point that passes first order only;
  `min_{x ≥ 0} −½x²` at `(0, 0)`, a maximum with a weakly active bound, and `min −x₁² + x₂²` with
  the duplicate rows `x₂ = 0`, `2x₂ = 0`, both `FirstOrder`, never `SecondOrder`.

### M16.3 Trust-region interface and Steihaug–CG

- The trust-region state machine (radius update, acceptance ratio) beside §9.1's line searches;
  Steihaug–CG over Hessian–vector products [Steihaug83].

### M16.4 Moré–Sorensen and bounds

- The exact subproblem for small dense problems through M1.10 [MoreSorensen83]; the projected step
  for bounds; the trust-region row of §11.3's oracle selection (M10.6).

### M16.5 Least-squares form and Levenberg–Marquardt

- `Residuals`, `Loss`, `mkResiduals` and `minimizeLsq` (§14.2, §14.10); Levenberg–Marquardt with
  Moré's scaling [More78], with steps through M8.2's sparse least squares, or LSMR on `J` as an
  operator past the memory budget; results verified
  as a bounds-only `Nonlinear` through M16.2.

### M16.6 Robust losses and geodesic acceleration

- The corrector of §14.6: [Triggs00]'s correction where `ρ''(s) > 0`, and `√ρ'` scaling where
  `ρ''(s) ≤ 0`, as Ceres does. The Huber, Cauchy, soft-ℓ₁ and arctan losses, all of which take the
  `√ρ'` branch everywhere, which a property test fixes.
- Tests: a user loss with `ρ'' > 0` that exercises the correction; Cauchy outliers at `s > 1`,
  where the correction's factor would be negative, give finite steps; the comparison with SciPy's
  clamped factor on the outlier problems, recorded in §14.6.
- Geodesic acceleration [Transtrum12] as an option.

### M16.7 Campaign

- MGH and NIST StRD in `bench/PINS`; the reference harness runs SciPy's `least_squares` and
  `minimize` (§14.12); results recorded in §14.12.
- [BAL]'s problems in `bench/PINS` with a loader in `nesterov-bench` that builds the residual form,
  sparse Jacobian included; with Huber and Cauchy losses against SciPy's `least_squares`, and Ceres
  when installed.

---

## M17 — expressions and derivatives

Exit: derivatives equal exact rational evaluation on random graphs; the cost ratios of [Griewank08]
met by benchmark (§18).

### M17.1 `Nesterov.Expr`

- `Nesterov.Expr` is already in `nesterov`, with its check, canonicalizer and parameter maps (M9.1,
  M9.6, M9.10, M9.12; D27). This step extends it; the typed layer is unchanged.
- The nonconvex atoms of §14.3, each with its domain, smoothness flag and derivative rules; the
  normal form of §14.3 in the smart constructors (constant products and quotients as scalings,
  `e * e` and `e ^ 2` as `square`; a quotient by `0`, or by a constant whose reciprocal overflows,
  left a quotient, with a test that it evaluates to `OutOfDomain`), with the property that a term
  built through `Num` and through the typed atoms hashes equal; the hash-consed graph and its
  topological order.

### M17.2 Interval evaluation

- Interval extensions of every atom over M13.3's `Nesterov.LinAlg.Interval`: one ulp for correctly
  rounded operations, and for each libm function its own bound from a per-platform table (§14.3);
  interval convexity of each atom on a box.
- Bounds for the auxiliary variables of nonlinear atoms in a `MixedModel` disjunct, by interval
  evaluation over the model's bounds (§13.7), which opens Big-M and the convex hull to those
  disjunctions; one whose bounds are still infinite stays branched on, with a test.
- With these, membership in `Exponential*`, `Power*` and `GenPower*` proved by outward-rounded
  evaluation, and §13.3's `d̄_b` for those blocks, which until now made a bound `WithinTolerance`.
  Property: the M13.3 conic-correction property with `Exponential` and `Power` blocks, including
  dual points whose `Double` projection lands just outside `K*`.
- Property: enclosure at sampled points, in exact arithmetic where the atom is rational; the libm
  table checked against higher-precision evaluation on CI's platforms.

### M17.3 Reverse mode

- The tape in `ST`, forward and reverse sweeps, `OutOfDomain` as a value; allocation-free
  re-evaluation, with a benchmark and baseline row.

### M17.4 Sparse Jacobians and Hessians

- Patterns from the graph; colorings [Gebremedhin05]; compressed Jacobians; forward-over-reverse
  Hessians of the Lagrangian with star coloring.
- *(may split)* Jacobians first; Hessians second.

### M17.5 Nonlinear models

- `NExpr` with its `Num`, `Fractional` and `Floating` instances; `nlVariable`, constraints,
  `liftDCP`, `fromDCP`, `packN`, `unpackN`, `startAtN`, `NObjective` with `minimizeN` and
  `maximizeN`, `nvalue`, `multiplier`, `asMultiplier`, `NModel`, and compilation to
  `NonlinearProblem` and `Nonlinear` (§14.2, §14.11); `solveNL` and `solveGlobalM` take
  `Query 'NoDuals`, with a should-not-compile fixture for `dual` on a handle lifted by `liftDCP`.
  `intVariable` waits for M23.3, because only a global search (M22.4, M23.2) can solve it.
- A test that `linear`'s own operators work on `V3 (NExpr m Identity)`, from `unpackN` of an
  `nlVariable` back through `packN` into `(<=.)` and `nvalue`; a test that `startAtN` writes the
  start into the compiled `NonlinearProblem` (its use by a local solve is tested in M18.8), and
  that `startAtN` on a non-variable, twice on one variable, or with a NaN or
  infinite value gives `NLModelOutcome`'s `Invalid`.
- `solveNL` here routes only DCP-valid models, to the convex core by rule 2 of §14.10, and gives
  every other model `Global (unsolved reason)`, `Unsupported`, until M18.8 builds `planNonlinear`
  with its other rules; M18.8 extends `solveNL`, it does not define it again.
- Conic-only leaves recorded in the graph; a test that a nonconvex model with a `psdVar` or a
  `lambdaMax` from `liftDCP` is `Unsupported`, naming the construct, while the same
  construct in a DCP model goes to the convex core (§14.10), also when the user names a local
  solver (rule 1); the outcome is `Global (unsolved reason)`. The same DCP model given to
  `solveGlobalM` is `Unsupported` too.

### M17.6 The `.nl` reader

- `Nesterov.IO.Nl`: the text and binary forms of [Gay05], into `Nesterov.Expr`; round trips through
  a writer. `NonlinearProblem`'s `kinds` filled from the header's integer counts (`nbv`, `niv`, and
  the nonlinear integer counts `nlvbi`, `nlvci`, `nlvoi`), in the variable order [Gay05] fixes; a
  test on a file with binary and integer variables in both linear and nonlinear positions.
  Hock–Schittkowski and the CUTE subset, from the source M16.1 chose, in `bench/PINS`, with the
  subset fixed.

---

## M18 — local NLP

Exit: on Hock–Schittkowski and the CUTE subset, a failure rate no worse than Ipopt's plus five
points (§18).

### M18.1 The NLP KKT system

- Assembly of the primal-dual matrix of §14.6 with a fixed pattern; factorization with pivoting
  (M1.13, D28); the inertia correction of [Ipopt] on `δ_w` and `δ_c`.
- Tests: an equality-constrained convex QP whose ordering puts a constraint row first; `min −x₁² +
  x₂²` subject to `x₁ = 0`, which must converge superlinearly with `δ_w = 0` near the solution.

### M18.2 Interior-point core

- Slacks, the barrier problem, the primal-dual step, fraction to the boundary, the monotone barrier
  update, the in-solver termination; the problems of §14.12 that are convex reach the convex core's
  objective.

### M18.3 Filter line search

- The filter, the switching condition, second-order corrections [FletcherLeyffer02].

### M18.4 Restoration

- The ℓ₁ restoration problem as a nested solve; `LocallyInfeasible`; corpus cases of infeasible
  NLPs.

### M18.5 Robustness

- Gradient-based scaling with power-of-two factors; the analysis of §14.5; the set-backs and the
  fallback chain; L-BFGS in place of the Hessian.

### M18.6 Adaptive barrier

- The update of [NWW09] as an option; benchmark against the monotone one and record the default.

### M18.7 SQP

- The active-set SQP with damped BFGS and QP subproblems through M8.5; warm starts; sessions for
  sequences of NLPs.

### M18.8 Selection

- `planNonlinear` with the rules of §14.10, including the DCP rule (D25), which puts the
  objective's constant and sense into the `Problem` (§5.1), and integer variables routed before
  rule 1, to outer approximation when the relaxation is proved convex and to spatial branch and
  bound otherwise, with a named solver used for incumbents only; `NLOutcome`, `solveNonlinear`, and
  `minimizeLocal` (M16.2) and `solveNL` (M17.5) extended to the full rules; the golden table of
  plans, with a row for a named local solver on an integer problem, and one for an integer model
  with a `psdVar` that passes the DCP check, which is `Unsupported` (§14.10). Spatial branch and
  bound has no solver until M22.4, nor outer approximation until M23.2; until then each gives
  `Global (unsolved reason)`, `Unsupported` with the plan's reason, never a local outcome. A test:
  `minimize (x − 3)² + 5` reports `5`, and `maximize` of its negation `−5`, under `Convex` as under
  `Local`.

### M18.9 Multistart

- `Nesterov.Frontend.Multistart`, not a solver module (DESIGN §14.6): scrambled Sobol sequences
  [JoeKuo08] in `Nesterov.Random` (M13.9), seeded from settings, for the starts; clustering
  [RinnooyKanTimmer87]; reached through `NLSettings`' `starts` from `minimizeLocal`, `minimizeLsq`
  and rules 4–7 of `planNonlinear`, with a golden plan row; `starts > 1` with an unbounded variable
  is `Refused`, with a test. `nesterov-blackbox` imports both from `nesterov`, which cannot import
  from it (DESIGN §1.3).

### M18.10 Campaign

- Hock–Schittkowski and the CUTE subset against Ipopt, with every point through the KKT verifier.
- [PGLibOPF]'s cases, read from MATPOWER files by a loader in `nesterov-bench` into a
  `NonlinearProblem` in polar form, and [COPS]'s problems, written as nonlinear models from the
  report at sizes fixed in `bench/PINS`, with the report's start points through `startAtN`; both
  against Ipopt.
  Report M1.13's delayed pivots and reallocations per problem. **Answer D-deferred-13** if its
  trigger fires.

---

## M19 — sequential convex methods and structure

Exit: [ShenDCCP]'s examples, written from the papers, reach the published values; the network
simplex beats the dual simplex on the [DIMACS1] set of §17.2 (§18).

### M19.1 The DC interface

- `Nesterov.DCP.DC`: `DCModel`, `liftDC`, `(<=~)`, `startAt`, `DCObjective`, `minimizeDiff`,
  `minimizeDC`, `DCModelOutcome`
  (§14.11), with should-not-compile fixtures for a concave part where a convex one is required
  (§15.13) and for `(<=~)` inside `Model` given to `solveModel` or `compile` (§15.8).

### M19.2 The convex–concave procedure

- Linearization as parameters of a compiled model (M9.12), the intercept `αᵢ` and gradient `γᵢ` of
  §14.7, with a test that the subproblem compiles without `NotDpp`; `Invalid` for a conic-only
  construct on a subtracted side; the penalty variant with a growing weight [Lipp16]; the start from
  `startAt` or from the seeded draw, with a test that circle packing does not stall at its first
  step; the penalty weight `τ_k` as a `'NonNeg` parameter beside `αᵢ` and `γᵢ`; `LocallyOptimal
  Critical` at the final linearization point `x_k`, with the claim carrying the final subproblem,
  its primal–dual pair and `τ_k`, but no parameter map; `minimizeDC` takes `Query 'NoDuals`.
- The check behind `Critical` in `Nesterov.Verify` (§14.4), without a solver: the parameter map
  rebuilt from the model through `Nesterov.Expr.Param`, `αᵢ, γᵢ` through M17.1–M17.3 and the
  claim's `τ_k > 0`, the subproblem it gives at the point compared exactly with the claim's, the
  point equal to the subproblem's variable columns to the tolerance, the penalty slacks zero,
  original-space feasibility, with conic-only rows evaluated at the point (zero slacks, the claim's
  auxiliary columns), and §6.6's conic KKT tests on the subproblem's primal–dual pair. Tests: a
  claim whose subproblem has a different convex part, a nonzero penalty slack, or `τ_k ≤ 0` is
  rejected; so is a subproblem compiled from a model with a different convex part, which agrees
  with its own map but not with the model's; a claim whose `τ_k` differs from the one in its
  subproblem is rejected by the exact comparison.
- The examples of [ShenDCCP] and [Lipp16] (circle packing, boolean least squares, phase retrieval,
  and the others they report), written from the papers only, never from DCCP's GPL source (§22.3).

### M19.3 Several objectives

- `paretoWeighted` and `paretoEpsilon` with the signatures of §14.11 and `ParetoPoint`, compiled
  once and re-solved per vector; the dominance filter over each point's objective vector; tests that
  both agree on the supported points of convex problems, that a mixed `minimize`/`maximize` list
  gives the same front as its negation, that a negative weight or a vector of the wrong length is a
  `ParamError` in that point only, and that a `NotDpp` model, or an objective index out of range, is
  a `CompileError`; that `paretoEpsilon` takes `k − 1` bounds, in the order of the other objectives,
  and gives `WrongLength` for `k`; and that an empty list of objectives is `NoObjectives` from both
  functions, even with no vectors.
- The bi-objective generators of §14.12 in `nesterov-bench`: fronts equal to the closed forms to
  tolerance, and portfolio points equal to direct solves.

### M19.4 Network simplex

- Recognition of node–arc incidence structure (§10.8); spanning-tree bases with strongly feasible
  pivots [AhujaMagnantiOrlin]; certificates; rule 3 of §11.3 and the capability row (§11.2).
- When 10.8 is planned: no dualization, no row or column scaling (only `σ`), and only the presolve
  reductions of §11.3 that keep the incidence structure. Tests: a NETGEN instance with `n ≫ m`
  and unequal node degrees reaches the network simplex undualized with `±1` entries, and the
  working problem passes recognition again.
- Its kernels in `Nesterov.Solver.Network.Internal.**`, added to rule 6's list and lint
  fixture (DESIGN §2.6).

### M19.5 Campaign

- The [DIMACS1] set of §17.2: NETGEN, GRIDGEN and GOTO instances at pinned seeds, with a
  DIMACS-to-MPS converter in `nesterov-bench`, in `bench/PINS`; against the dual simplex and HiGHS.
  These are not the instances M19.4 was developed on (§17.3).

---

## M20 — black box

Exit: on BBOB, CMA-ES and BOBYQA no worse than pycma and PRIMA; Bayesian optimization no worse than
BoTorch's default at small budgets (§18, §14.12).

### M20.1 The package and ask/tell

- `nesterov-blackbox`: `BlackBox`, `Observation`, `Evaluated`, `setup`/`ask`/`tell`/`best`, the
  pure driver `minimizeBB` and the `IO` driver `minimizeBBIO` with `async`, both returning
  `Either SetupError (Result BlackBoxOutcome)` with set-backs in the `Report`, resumption by
  replay, `BlackBoxOutcome` with `BestFound` and `NoneFound` (§14.9). Tests: every evaluation
  `Failed`, and a deadline before the first observation, give `NoneFound`; an invalid space gives
  the `SetupError`. The package's `-O2` (D6).
- The seeded generator (D21) and scrambled Sobol sequences [JoeKuo08], from `nesterov`'s
  `Nesterov.Random` (M13.9, M18.9); if M20 runs before M18.9, the Sobol sequences are written there,
  in `nesterov`, not here.

### M20.2 Test functions and the reference harness

- The `bbob` functions ported from [COCO] into `nesterov-bench` (header and notices row; DESIGN
  §22.3 item 2), with classic small functions;
  pycma, PRIMA and BoTorch in `bench/reference/`.
- *(may split)* the `bbob-noisy`, `bbob-constrained`, `bbob-mixint` and `bbob-largescale` suites
  from the same source, for M20.5, M20.10 and M20.11 (§14.12).

### M20.3 Nelder–Mead

- With adaptive parameters [GaoHan12] and restarts.

### M20.4 BOBYQA

- Quadratic models from `2n + 1` interpolation points with the minimum-Frobenius-norm update, the
  bound-constrained trust-region step and the geometry step of [Powell09], written from the paper;
  PRIMA (§22.3) is the reference in `bench/reference/`, and nothing is ported.
- Tests: no evaluated point leaves the bounds; quadratics solved in few evaluations; determinism
  goldens (§14.12). [MoreWild09]'s problems, built on M7.1's MGH oracles, by data profiles against
  PRIMA.
- Its kernels in `Nesterov.BlackBox.Internal.**`, shared with M20.8 and M20.9, added to rule 6's
  list and lint fixture (DESIGN §2.6).

### M20.5 COBYLA

- Linear models over `n + 1` points, the trust-region step on the merit function with its penalty
  update, and black-box constraints from `Observation` [Powell94], written from the paper; failed
  evaluations as infeasible points (§14.9).
- Tests: as M20.4, with feasibility of the returned point checked on small constrained problems.

### M20.6 CMA-ES

- With IPOP and BIPOP restarts [Hansen16].

### M20.7 Differential evolution

- [StornPrice97]'s mutation and crossover with self-adaptive `F` and `CR`. The self-adaptation
  scheme's paper is added to §22.2 and checked in M0.9's way before code cites it. Integer and
  categorical coordinates by rounding inside the evaluation map; the seeded generator (D21).
- Tests: determinism goldens; integer coordinates of evaluated points are integral.

### M20.8 Gaussian processes

- Kernels, input and output transforms, the posterior through M1.9's Cholesky with growing jitter,
  the marginal likelihood and its gradient, the priors of [Hvarfner24], fitting by M7.10.
- Tests against a dense closed form and finite differences.

### M20.9 The Bayesian optimization loop

- Log expected improvement, upper confidence bound and probability of improvement with hand-written
  gradients; acquisition optimization from raw Sobol candidates; the initial design; the fallbacks
  of §14.9.

### M20.10 Noise, batches and constraints

- Noise models; log noisy expected improvement; Monte Carlo batch acquisition over fixed base
  samples; constraint GPs and failed evaluations.

### M20.11 Mixed inputs and trust regions

- Integer and categorical inputs; TuRBO [TuRBO].

### M20.12 Selection and campaign

- `planBB` (§14.9); `bbob` in dimensions 2 to 20 against the references over many seeds in the
  nightly job; `bbob-noisy` for the noise models, `bbob-constrained` for COBYLA and constraint GPs,
  `bbob-mixint` for integer inputs and differential evolution, and `bbob-largescale` for TuRBO and
  CMA-ES, reported the same way.
- [MoreWild09] by data profiles for BOBYQA and Nelder–Mead against PRIMA.
- For Bayesian optimization against BoTorch: BoTorch's synthetic functions, ported into
  `nesterov-bench` (header and notices row), the engineering design problems that M16.1 sourced, and
  [LassoBench] in `bench/reference/`.

---

## M21 — release 0.3

Exit: §14.12's local and black-box sets reported against every reference (§18).

### M21.1 The campaign

- M16.7, M18.10, M19.5 and M20.12 rerun together on stated hardware; the report under
  `bench/results/`.

### M21.2 Hardening

- One PR per failure class, each adding corpus cases, as M12.2.

### M21.3 Documentation and release

- Tutorials for nonlinear models, least squares, the convex–concave procedure and black-box
  optimization; the citation page extended to §14's sources; changelog, Hackage candidates, then the
  release, the first to include `nesterov-blackbox` (M12.5).

---

## M22 — global optimization

Exit: on the MINLPLib nonconvex continuous and QPLIB nonconvex continuous subsets, a solved count no
worse than half of SCIP's, and no reported optimum below a known one; no corrected moment bound on
the polynomial set above its known optimum (§18).

### M22.1 Bound tightening

- Feasibility-based tightening by forward and backward interval propagation (M17.2) at every node;
  optimization-based tightening at the root with a work limit; tightening by reduced cost.

### M22.2 Relaxations

- Convexity of subexpressions on a box; exact canonicalization of convex parts (§12.6); McCormick
  envelopes, secants and tangents; outward rounding of every coefficient (§14.8).
- Property: each relaxation is below the objective at sampled feasible points (§14.12).

### M22.3 αBB

- Interval Hessians and the αBB underestimator [alphaBB] for the remaining terms.

### M22.4 Spatial branching

- `Nesterov.Global.Search` over §13's search: branching variable and point, pseudo-costs, safe
  bounds, incumbents by M18 at selected nodes; `solveGlobal`, `solveGlobalM`.
- A node whose auxiliary variable has an unbounded interval gets the bound `−∞` and is branched,
  unless its entry of `r_d` is exactly zero, every cone block whose slack involves it has
  `d̄_b = 0`, and it is outside the support of `P` (§14.8). A variable unbounded because it occurs
  only linearly or in convex terms uses §13.3's free-variable fallback, `WithinTolerance`, when
  those conditions fail. A test: on `min x₁² − log x₂` over `[0, 1]²`, the term `x₁²` never makes a
  node's bound `−∞`; an `.nl`-style `minimize objvar` subject to `f(x) − objvar ≤ 0` with
  `objvar` unbounded above prunes nodes, with a `WithinTolerance` bound if tightening leaves it
  unbounded, and never gives `NaN` in the minimum-width check.
- `GlobalSettings`' minimum box width and the `MinimumWidth` stop (§14.8, §5.4).
- The `UnboundedRelaxation` stop (§14.8, §5.4): a relaxation's ray that is zero on every variable and
  auxiliary variable of the nonconvex terms ends the search when there is an incumbent, and
  otherwise sets the objective to zero until one is found or the tree is exhausted. Tests, with
  default settings: `min −t + sin x` with `t ≥ 0` and `x` in `[0, 1]` ends at the root with
  `Feasible`, the bound `−∞` and `UnboundedRelaxation`; the same with `t` an integer variable, once
  M23.3 lands; with the constraint `sin x ≥ 2` added it ends `Infeasible`; `min log x` over `[0, 1]`
  still ends with `MinimumWidth`, since its ray moves the auxiliary variable of `log x`.
- Tests: the brute-force property for nonconvex box QPs (§14.12); node counts as goldens;
  `min log x` over `[0, 1]` ends with the bound `−∞`, `Safe`, and `MinimumWidth`, with default
  settings; `min −log x` over `[0, 1]` (an epigraph variable in an exponential-cone slack) never
  gives `NaN`.

### M22.5 Shor and moment bounds

- The Shor relaxation for QCQP and the moment relaxation for polynomials, through the semidefinite
  interior-point method; the rigorous correction of [Jansson08].
- Relaxations posed on the box, with the redundant constraint `Σᵢ (xᵢ − lᵢ)(uᵢ − xᵢ) ≥ 0` and the
  eigenvalue bound for [Jansson08] taken from it (§14.8); a problem with an unbounded variable gets
  no moment bound.
- Tests: the example polynomials of [GloptiPoly3] and [TSSOS], each over its box (§14.12), whose
  corrected bounds, lower bounds only, must not exceed the known optima; Motzkin's bound is finite
  over its box at the order given.

### M22.6 Campaign

- The nonconvex continuous instances of MINLPLib (which absorbed GLOBALLib) and the nonconvex
  continuous part of QPLIB, read by the `.qplib` converter extended to quadratic constraints (the
  graph `Nesterov.IO.Nl` builds, DESIGN §17.2), and fixed in `bench/PINS`,
  against SCIP and Couenne, with every reference incumbent verified.

---

## M23 — MINLP

Exit: on the MINLPLib subset, a solved count no worse than half of SCIP's (§18).

### M23.1 Integers in the spatial search

- §13's integer presolve, cuts on linear rows and heuristics, with M18 polishing incumbents.

### M23.2 Convex MINLP

- Outer approximation with gradient cuts for convex nonlinear constraints, proved convex by the DCP
  check or by interval analysis (§14.8), and `planNonlinear`'s route to it for integer problems
  whose relaxation is proved convex (§14.10), with a golden plan row; unbounded `x ≥ 0` variables
  accepted, their node bounds `WithinTolerance` as in §13.3.
- The convex instances of MINLPLib, by its convexity flag, in `bench/PINS`, against Bonmin and SCIP
  (§14.12).

### M23.3 Integer nonlinear models

- `intVariable` in `NModel` (§14.11), routed to a global search ahead of §14.10's rules (outer
  approximation when the relaxation is proved convex, spatial branch and bound otherwise);
  `solveGlobalM` and `solveNL` with integers; a test that `multiplier` gives `Nothing` under a
  global outcome.

### M23.4 Campaign

- The MINLPLib subset, fixed in `bench/PINS`, against SCIP and Couenne.
- QPLIB's mixed-integer nonconvex QP and QCQP instances, read by the `.qplib` converter (with
  integrality from the file's variable types) from the archive M22.6 pins, against SCIP and
  Couenne.

---

## M24 — release 0.4

Exit: §14.12's global sets reported against every reference (§18).

### M24.1 The global campaign

- M22.6, M23.2's convex MINLP set and M23.4 rerun together on stated hardware, with every reference
  incumbent verified; the report under `bench/results/`.

### M24.2 Hardening

- As M12.2.

### M24.3 Documentation and release

- A tutorial for global optimization; changelog, Hackage candidates, then the release.
