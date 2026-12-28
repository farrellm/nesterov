# Nesterov — Design

An optimization library in Haskell with a convex core. The core is a suite of solvers
(interior-point, operator-splitting and other first-order methods, line-search methods for smooth
problems, and specialized solvers), one front end that chooses among them, and a
disciplined-convex-programming (DCP) modelling language whose rules are checked by GHC's type
checker. Around the core are mixed-integer programming (§13) and nonconvex optimization (§14):
local nonlinear programming, global optimization by spatial branch and bound, and black-box methods,
Bayesian optimization among them. The goals, in order, are **robustness** and **speed**, and no
result claims more than its method can prove (D19).

This document is the architecture: what to build, in what order, with which boundaries, and how each
piece is tested. There is no code yet. When code exists and the two disagree, this document is the
intent and the code is behind. [`PLAN.md`](./PLAN.md) breaks the milestones of §18 into single pull
requests. The repository conventions are canopy's (`../canopy`), which are cassini's, on purpose, so
that this project does not re-argue them (§2).

The library is named for Yurii Nesterov, whose work runs through most of it: the theory of
self-concordant barriers, the Nesterov–Todd scaling, and accelerated gradient methods (§9.2). The
project is not affiliated with him.

## 0. Scope and conventions

### 0.1 What this covers

| Part | Substance | § |
| :--- | :--- | :--- |
| Shape | The central decisions, the seven packages, the pipeline | §1, §2 |
| Prior art | Clarabel, OSQP, SCS, HiGHS, CVXPY, what MOSEK does for robustness, Primal, and the nonlinear, global and black-box solvers | §3 |
| `nesterov-linalg` | Sparse and dense kernels: ordering, LDLᵀ, refinement, Krylov methods | §4 |
| Problem forms | The conic form, the oracle form, cones, outcomes and certificates | §5 |
| Robustness layer | Analysis, presolve, scaling, the dualizer, one verifier, fallback | §6 |
| Solvers | Interior-point (§7), first-order and splitting (§8), smooth and line-search (§9), specialized (§10) | §7–§10 |
| Front end | Classification, automatic solver selection, sessions | §11 |
| `nesterov-model` | The typed DCP modelling language over `linear`'s vector spaces; nonlinear models (§14.11) | §12 |
| Mixed-integer programming | Integer, semi-continuous and SOS variables, disjunctions; branch and cut; outer approximation | §13 |
| Nonconvex optimization | Graded outcomes; derivatives from expression graphs; local NLP, trust regions and nonlinear least squares; the convex–concave procedure and multi-objective scalarization; spatial branch and bound and MINLP; black-box methods and Bayesian optimization (`nesterov-blackbox`) | §14 |
| Type discipline | Where compile-time guarantees replace runtime checks, collected | §15 |
| Plans | Testing, benchmarks, milestones, risks, decisions, future work | §16–§21 |
| Sources | Algorithms, software, data, and attribution | §22 |

### 0.2 What this does not cover

Stochastic gradient methods for training models, GPU execution, multi-threaded factorization,
arbitrary-precision arithmetic, automatic differentiation of Haskell functions (derivatives come from
expression graphs, §14.3, or from the user), and bindings from other languages. Each is in §21 with
what the design must not foreclose. Problems are finite-dimensional, with `Double` data. Every
problem is deterministic except a black-box objective, which may be noisy (§14.9).

### 0.3 Vocabulary and notation

| Term | Meaning |
| :--- | :--- |
| **conic form** | The standard problem (P) below. Every modelled problem and every LP, QP, SOCP, SDP, exponential- and power-cone problem reduces to it. |
| **oracle form** | A problem given by functions (value, gradient, optionally Hessian or proximal operator), not data (§5.2). |
| **cone** | One of the primitive cones of §5.3. `K` is a Cartesian product of them, `K*` its dual. |
| **certificate** | A vector that proves infeasibility of (P) or of (D) (§5.4). |
| **outcome** | What a solve returns: a solution, a certificate, or a stop reason with the best iterate (§5.4). |
| **original / working space** | The problem as given, and the problem after presolve, dualization and scaling (§6). Solvers see only the working space. |
| **verifier** | The one piece of code that measures residuals in the original space and decides the reported status (§6.6). |
| **atom** | A function the modelling language knows, with its curvature, sign and monotonicity (§12.3). |
| **plan** | The front end's choice: a solver, its settings, its fallbacks, and the reasons (§11.3). |

The conic form and its dual, with `P ⪰ 0` symmetric, `A ∈ ℝ^{m×n}`:

```
(P)  minimize    ½ xᵀP x + qᵀx            (D)  maximize   −½ xᵀP x − bᵀz
     subject to  A x + s = b                   subject to P x + Aᵀz + q = 0
                 s ∈ K                                    z ∈ K*
```

This is the form of Clarabel and SCS 3 (§3). Residuals, used throughout:

```
r_p = A x + s − b        r_d = P x + Aᵀz + q        gap = xᵀP x + qᵀx + bᵀz
```

### 0.4 Citations

Sources are listed in §22 and cited as [Key]. Following canopy's rule (its §0.4), this document does
not restate facts *about* sources. Where a source's content *is* the design (the homogeneous
embedding, a termination test, the DCP composition rule) it is transcribed, because a pointer would
not be implementable. §22.5 says which citations were checked against the source when this document
was written and which are still to be checked (PLAN M0.9).

---

## 1. Architecture

### 1.1 The central decisions

**One conic form in the middle (D1).** Models, file formats and the raw API all produce (P); the
interior-point, splitting and simplex solvers all consume it. A quadratic objective is kept as `P`,
not rewritten as a second-order cone, because that is where Clarabel reports its largest advantage
over solvers that rewrite it [Clarabel]. Smooth problems given by oracles are a second, smaller form
(§5.2) with their own solvers (§9).

**Robustness is a layer, not a property of each solver (D2).** Analysis, presolve, scaling,
dualization, the termination definition, verification and fallback are written once (§6) and wrap
every solver. A solver works on a well-scaled problem in the working space and reports a claim; the
verifier checks the claim in the original space, and only the verifier's result is returned. This is
the main lesson of §3.6: MOSEK's reliability is mostly what surrounds its interior-point method.

**The interior-point method is the default (D3).** It is the most reliable method at high accuracy
across problem classes, and it produces certificates. First-order methods are chosen when their
advantages are needed: low accuracy, a sequence of related problems, or a factorization that will
not fit in memory (§11.3).

**The kernels are Haskell (D4).** Sparse LDLᵀ, ordering and the cone operations are written in
Haskell over unboxed mutable arrays in `ST`, allocation-free per iteration, and gated on allocation
in CI (§17). There is no C in the default build. A C or BLAS backend behind the same interface is a
deferred decision with a measured trigger (D-deferred-1).

**DCP is checked by the type checker (D5).** Curvature, sign, shape and the owning model are type
indices of an expression, and the composition rule is a closed type family (§12). A program that is
not DCP does not compile. A runtime-checked variant covers models whose structure depends on data.

**Claims are graded (D19).** A convex solve returns a verified optimum or a verified certificate
(§5.4). Once convexity is given up, a verified point proves only local optimality. A global claim
then needs a bound from a search tree, and a black-box method proves nothing beyond the values it
observed. Each grade has its own outcome type (§14.4), so a local or heuristic answer cannot be
read as `Solved`. A nonlinear problem that passes the DCP check is sent to the convex core, which
can make the stronger claim (D25).

### 1.2 The pipeline

```
 nesterov-model ─────┐
 MPS/QPS/CBF/SDPA ───┼─> Problem (original space)
 raw data ───────────┘        │
                              ▼
                analyze ─> classify ─> plan            §6.1, §11
                              │
          presolve ─> dualize? ─> scale                §6.2–§6.4   (each records its inverse)
                              │
                              ▼   working space
        IPM │ ADMM │ conic splitting │ PDHG │ simplex │ specialized     §7–§10
        (with integers: branch and cut, calling the above at its nodes   §13)
                              │   claim: point or certificate
                              ▼
          unscale ─> undualize ─> postsolve            §6.5
                              │
                              ▼   original space
              verify ─> outcome, or the next fallback  §6.6, §6.7
```

Nonlinear problems (§14.2) take the same path with their own transformations: a model that passes
the DCP check is canonicalized into (P) above; any other goes to a local or global nonlinear solver
behind the same analysis, scaling and verifier (§14.5). Black-box problems have no data to transform.
Their methods are driven by ask and tell (§14.9).

### 1.3 Packages, and the dependency rule

```
nesterov-prelude
      │
nesterov-linalg ──> nesterov ──┬──> nesterov-model
                               ├──> nesterov-io
                               ├──> nesterov-blackbox
                               └──> nesterov-bench (uses all)
```

A package depends only on packages to its left. Within `nesterov`, modules are layered and the
layering is a lint rule (§2.6). §2.1 says why the packages split where they do.

### 1.4 The shape of computation

A solver is a **state machine over a preallocated workspace**:

```haskell
setup  :: Settings -> Working -> ST s (Either SetupError (Workspace s))
step   :: Workspace s -> ST s StepResult        -- one iteration; allocates O(1)
claim  :: Workspace s -> ST s Claim             -- current point or certificate, working space
```

Drivers own the loop. The pure driver runs `step` to a status or an iteration limit, and is a pure
function of its inputs: the same problem and settings give the same bits. The `IO` driver adds a
deadline, a cancellation callback and an iteration callback for logging; it is the pure driver's
loop with those three checks between steps. Nothing in the library prints.

Because iteration is `step`, three things come for free: a fallback can stop one solver and start
another from its point (§6.7); a session can update data and continue (§11.4); and a test can assert
on every intermediate state.

A black-box method cannot call its objective from `ST`, so it is a state machine of a second shape,
`ask` and `tell` (§14.9, D22). The evaluation happens between the two, in whatever the caller
chooses. The drivers keep the same division of labour.

---

## 2. Repository and infrastructure

Taken from canopy (`../canopy/DESIGN.md` §2 and `../canopy/CLAUDE.md`), with deviations stated.

### 2.1 Packages

A root `cabal.project` lists seven packages, each in a directory of its own name:

| Package | Holds | Depends on (beyond prelude) |
| :--- | :--- | :--- |
| `nesterov-prelude` | `Nesterov.Prelude`: relude through mixins (§2.3) | `relude` |
| `nesterov-linalg` | `Nesterov.LinAlg.*`: vectors, CSC matrices, ordering, LDLᵀ, dense factorizations, Krylov methods (§4) | `vector`, `primitive` |
| `nesterov` | `Nesterov.*`: problem forms, cones, the robustness layer, every solver, the front end, branch and cut (§5–§11, §13), the expression term with its value-level DCP check, canonicalization and parameter maps (§12.6–§12.8), its derivatives, the nonlinear and global solvers (§14), and `Nesterov.Random`: the seeded `splitmix` generator of D21 and scrambled Sobol sequences [JoeKuo08], which branch and cut's heuristics, multistart, the convex–concave procedure and `nesterov-blackbox` all draw from | `nesterov-linalg`, `vector`, `optics-core`, `optics-th`, `splitmix` |
| `nesterov-model` | `Nesterov.DCP.*`: the typed modelling language over `Nesterov.Expr` (§12); `Nesterov.Model.Nonlinear.*`: nonlinear models (§14.11) | `nesterov`, `nesterov-linalg`, `vector`, `linear`, `optics-core` |
| `nesterov-io` | `Nesterov.IO.*`: MPS, QPS, CBF and SDPA readers and writers, with integrality (§13.8); the AMPL `.nl` reader (§14.12) | `nesterov`, `nesterov-linalg`, `vector`, `bytestring` |
| `nesterov-blackbox` | `Nesterov.BlackBox.*`: ask/tell methods, derivative-free methods, CMA-ES, differential evolution, Bayesian optimization (§14.9) | `nesterov`, `nesterov-linalg`, `vector`, `optics-core`, `optics-th`, `async` |
| `nesterov-bench` | The benchmark harness and its executables (§17), with the converters of §17.2 (SeDuMi `.mat`, DIMACS, MATPOWER, LIBSVM). Not published. | all of the above, `aeson`, `zlib` |

The last column lists direct dependencies: cabal requires a package that a module imports to be in
that package's own `build-depends`, even when another dependency brings it in. `optics-th` is the
home of `makeFieldLabelsNoPrefix` (§2.7), which every package with a settings record uses.

**Why split there.** The trigger is dependency divergence, as in canopy (its §2.1). `linear` brings
`lens` and its tree, which a user of the solvers should not pay for. The kernels have a second
plausible consumer and no dependency on the problem forms. Readers are needed by benchmarks and by
few users. The solvers are *not* split from each other: they share one dependency set and one
problem type, and the front end needs all of them. The nonlinear and global solvers stay in
`nesterov` for the same reason: they use its KKT machinery, its verifier and the search of §13.
The black-box methods are split off (D23). They need `async` for concurrent evaluation, the front
end never selects them, because only the user can supply an evaluator, and few users of the convex
solvers want them.

**The modelling package was renamed** from `nesterov-dcp` to `nesterov-model` on 2026-12-09
(D20), when it gained nonlinear models. Its typed convex modules keep the `Nesterov.DCP.**` names,
so §12 and its citations are unchanged.

**What lives below the typed layer** (D27, 2026-12-10). Everything that works on the untyped term
is in `nesterov`, not `nesterov-model`: the term itself (`Nesterov.Expr`), the value-level DCP
check (`Nesterov.Expr.Convexity`, §12.8), canonicalization into (P) (`Nesterov.Expr.Canon`, §12.6)
and the affine map from parameter values to problem data (`Nesterov.Expr.Param`, §12.7). Three
parts of `nesterov` need them, and `nesterov` cannot depend on `nesterov-model` (§1.3): the front
end routes a DCP-valid `NonlinearProblem`, including one read from a `.nl` file, to the convex core
(§14.10); the global solver canonicalizes convex subexpressions and proves convexity (§14.8); and
the convex–concave procedure compiles its subproblem once and re-solves it (§14.7). None of the
three needs `linear`, a curvature index or a model tag. `nesterov-model` is the typed facade over
these functions: `linear` shapes, curvature and sign indices, the rank-2 model tag and `Query`.

### 2.2 Toolchain

GHC 9.12.4, cabal 3.16.1.0, `default-language: GHC2024`, `base ^>=4.21.2.0`, ormolu 0.8.0.2, hlint
3.10, doctest 0.25.0: canopy's exactly, so the projects share one installed toolchain. Python 3 for
the check scripts and for the reference-solver harness (§17.4), which is never needed to build or
test.

### 2.3 The prelude

`nesterov-prelude` is canopy-prelude's design: relude through `mixins`. Nothing is subtracted for
`effectful`, which this project does not use (§2.7). Every consuming stanza carries:

```cabal
  build-depends:    base, nesterov-prelude, ...
  mixins:
    base hiding (Prelude),
    nesterov-prelude (Nesterov.Prelude as Prelude)
```

D-deferred-2: whether the published libraries keep depending on `nesterov-prelude`.

### 2.4 Warnings, extensions and optimization

canopy's two `common` stanzas, copied into every `.cabal`, kept equal by
`scripts/check-common-stanzas.sh` (canopy's):

```cabal
common warnings
  ghc-options:
    -Wall -Wcompat -Widentities -Wincomplete-record-updates
    -Wincomplete-uni-patterns -Wmissing-export-lists -Wpartial-fields
    -Wredundant-constraints -Wmissing-deriving-strategies -Wunused-type-patterns

common extensions
  default-extensions:
    OverloadedRecordDot
    OverloadedStrings
    OverloadedLabels
```

CI adds `-Werror` from the command line. Per module, as needed: `StrictData` (every module that
defines a record, §15.6), `TypeFamilies`, `DataKinds` (in GHC2024), `UndecidableInstances` (the
type families of §12, which return `TypeError`), `MagicHash` and `UnboxedTuples` (kernels only).

**Deviation: `-O2` in the library stanzas of `nesterov-linalg`, `nesterov` and
`nesterov-blackbox`** (D6). canopy compiles libraries at cabal's default. Numeric kernels gain from
`-O2`'s specialization and `-fspec-constr`, and a user who forgets a project-level flag would get a
slow solver. `nesterov-blackbox` is numeric too: its Gaussian-process posteriors, acquisition
gradients and CMA-ES updates run inner loops over the dense kernels of §4.4. `nesterov-model` and
`nesterov-io` stay at the default, because their cost is compile time and parsing, not arithmetic.

### 2.5 Formatting and lint

ormolu (never `--no-cabal`) and hlint, both checked in CI. `.hlint.yaml` passes the three extensions
as `arguments`, since hlint does not read cabal files. Layering is an hlint `modules:` restriction
with fixtures in `lint/fixtures/{reported,allowed}` and `lint/check-layering.sh`, copied from canopy
with its traps (`within` is an allow-list, lists union across rules, `Foo.**` not `Foo.*`, and
`Main` is trusted with nothing).

### 2.6 Layering, enforced

By module name, across packages:

1. **`Nesterov.LinAlg.Internal.**` is private to `Nesterov.LinAlg.**`** (and its tests). These are
   the only modules that may use unchecked indexing (rule 6).
2. **Solvers do not see the original space.** `Nesterov.Solver.**` may not import
   `Nesterov.Problem.Original`, `Nesterov.Presolve.**` or `Nesterov.Frontend.**`. A solver cannot
   report an unverified result, because it cannot construct an `Outcome` (§15.2). A choice that
   needs the verifier, such as whether a polished point is better (§8.1), is made outside the
   solver: the solver returns both candidates in its `Claim`.
3. **Solvers do not see each other.** `Nesterov.Solver.X.**` is imported only by itself,
   `Nesterov.Frontend.**`, `Nesterov.Mixed.**` (branch and cut drives node solvers, §13.5),
   `Nesterov.Global.**` (spatial branch and bound drives node solvers, §14.8),
   `Nesterov.Sequential.**` (the convex–concave procedure drives a convex solver, §14.7),
   `Nesterov.BlackBox.**` (Bayesian optimization fits and searches with L-BFGS-B, §14.9),
   `Nesterov.Solver.NLP.**` (SQP drives the dual active set of §10.1 for its subproblems, and
   Levenberg–Marquardt the least squares of §10.3 for its steps, §14.6), `Test.**` and `Bench.**`.
   Shared machinery lives in `Nesterov.Cone.**`, `Nesterov.KKT.**` and `Nesterov.Solver.Common.**`.
   The projections onto simplices and norm balls of §10.7, and the proximal operators of `Simple`
   terms (§9.4) that use them, are shared machinery outside the solvers, in `Nesterov.Simple.**`,
   because `Nesterov.Verify` uses the conjugates `g*` and the projections onto `dom g*` they
   provide in the first-order test for `f + g` (§14.4) and imports no solver module (rule 4). The
   least-squares solvers of §10.3 and the structured regressions of §10.4 are one solver namespace,
   `Nesterov.Solver.LeastSquares.**`, because nonnegative least squares solves its passive-set
   subproblems through §10.3.
   The local nonlinear solvers are `Nesterov.Solver.NLP.**`, so rules 2 and 3 apply to them
   unchanged.
4. **`Nesterov.Verify` imports no solver, presolve or scaling module.** It is independent of what it
   checks. `Nesterov.Outcome.Internal`, which holds the outcome types' data constructors (§15.2), is
   imported only by `Nesterov.Verify`, which builds outcomes, and by `Nesterov.Outcome`, which
   defines the read-only pattern synonyms over those constructors; a pattern synonym can be defined
   only where the constructors are in scope. `Nesterov.Outcome` exports the synonyms and no
   constructor, and a should-not-compile fixture checks that nothing imported from it builds an
   outcome.
5. **`Nesterov.DCP.Internal.**` is private to `Nesterov.DCP.**`.** It holds the unchecked
   constructors of the typed expressions, which are the modelling language's trusted kernel
   (§12.2). The untyped term they wrap is `Nesterov.Expr` in `nesterov`, with its value-level
   check, canonicalizer and parameter maps, because the front end, the derivative code, the global
   solver and the convex–concave procedure need them too (§2.1, D27).
6. **Unchecked indexing only in `Internal` kernels.** `vector`'s `unsafeIndex`, `unsafeRead`,
   `unsafeWrite` and their relatives may be called only in `Nesterov.LinAlg.Index`, the module the
   `checked` flag switches (§2.7). It is exposed by `nesterov-linalg`, so it is not under rule 1.
   Its own indexing functions are an hlint `functions:` restriction with `within` set to the kernel
   namespaces: `Nesterov.LinAlg.Internal.**`, and in `nesterov` `Nesterov.Cone.Internal.**`,
   `Nesterov.KKT.Internal.**` (KKT assembly, §7.3), `Nesterov.Solver.Simplex.Internal.**` (the
   sparse LU and its updates, §10.5) and `Nesterov.Expr.Internal.**` (the derivative tape, §14.3).
   A new kernel namespace is added to this list, and to its lint fixture, in the PR that creates it,
   and every `PLAN.md` step that writes allocation-free mutable-array code outside these says which
   `Internal` namespace it adds: so far the presolve eliminations (M4.4), chordal decomposition
   (M5.6), coordinate descent (M8.4), the dual active set (M8.5), the network simplex (M19.4, its
   own namespace by rule 3) and, in `nesterov-blackbox`, `Nesterov.BlackBox.Internal.**` (M20.4,
   M20.8, M20.9).
7. **`Control.Lens.**` is banned everywhere.** `linear`'s lenses are van Laarhoven and are used
   through optics' `lensVL`, as canopy does for `lsp-types` (its §2.7).

### 2.7 House style

- **Pure functions and `ST`. No effect system** (D7, a deviation). canopy uses `effectful` because
  each subsystem has a real and a scripted interpreter. Here nothing does: a solver is a
  deterministic function of its inputs, and the only effects are the clock, cancellation and a
  logging callback, which the `IO` driver takes as three arguments (§1.4).
- **`optics`, never `lens`.** Record dot to read, labels to update, as in canopy. Settings records
  get labels with `makeFieldLabelsNoPrefix`.
- Explicit export lists; `Internal` modules hold representations and their siblings the API.
- No partial functions outside rule 6's kernels; no `unsafePerformIO`; no `error` for a condition
  data can cause. A numerical failure is a value (§5.4).
- Haddock on every export, with a 100% floor (`scripts/check-haddock.py`, canopy's). The Haddock of
  every algorithmic module names its source by §22 key.
- **Checked builds.** A cabal flag `checked` (off by default) replaces unchecked indexing with
  checked indexing and turns on the kernels' internal assertions. It is defined in every package
  with kernels: `nesterov-linalg`, `nesterov` and `nesterov-blackbox`. How far a command-line `-f`
  reaches is fragile (a package that lacks the flag, or a dependency such as `nesterov-linalg`,
  which holds `Nesterov.LinAlg.Index`, outside the targets), so the checked build is a project file,
  `cabal.project.checked`, which imports `cabal.project` and adds
  `constraints: nesterov-linalg +checked, nesterov +checked, nesterov-blackbox +checked`. CI runs
  every test suite twice, once with each project file.

### 2.8 CI

`.github/workflows/ci.yml`, canopy's structure, one GHC:

1. `cabal build all --enable-tests --enable-benchmarks --ghc-options=-Werror`
2. `cabal test all` for every suite, then again with `--project-file=cabal.project.checked` (§2.7)
3. doctests for `nesterov-linalg`, `nesterov`, `nesterov-model` and `nesterov-blackbox`
4. The should-not-compile fixtures of the modelling language (`scripts/check-dcp-rejects.sh`, §16.5)
5. `hlint`, `lint/check-layering.sh`, `scripts/check-common-stanzas.sh`
6. `ormolu --mode check $(git ls-files '*.hs')`
7. `cabal haddock` with the coverage floor
8. The allocation gate: each `tasty-bench` suite's CSV against its committed baseline, through
   `scripts/check-allocation.py` (canopy's). Allocation is machine-independent; time is reported,
   not gated.
9. `scripts/check-notices.py`: every file whose header names an upstream source has a row in
   `THIRD-PARTY-NOTICES.md`, and every row a file (§22.3).
10. The regression corpus: the small problems under `nesterov/test/corpus/` must reach their
    recorded status, objective and iteration count (§16.3).

A **nightly** job fetches the pinned benchmark sets (§17.2), runs the full campaign and the
reference solvers, and uploads the JSONL results. It does not gate merges; a regression there
becomes an issue and a corpus case.

**Renovate moves the workflow's actions and nothing else** (`.github/renovate.json`, canopy's D22):
digest-pinned, grouped weekly, minor and patch automerged. Toolchain versions, Hackage bounds,
benchmark-data pins (`bench/PINS`, sha256 per archive) and reference-solver pins
(`bench/reference/requirements.txt`, hashed) move by hand, each in a commit that says why.

### 2.9 Documentation surfaces

canopy's rule: `DESIGN.md` for decisions, `PLAN.md` for steps, each directory's `CLAUDE.md` for
local rules, `CHANGELOG.md` written as changes land, `THIRD-PARTY-NOTICES.md` for attribution.
**A decision that changes changes this document in the same commit.** D-numbers and section numbers
are cited from elsewhere; keep them stable. Deferred decisions are registered in §20.2 with
triggers; a fired trigger gets an answer, not a deletion. The sections were renumbered once, on
2026-12-09, before any code existed, so that mixed-integer and nonconvex optimization sit with the
other solvers and the references come last. Section numbers are fixed from M0 onward.

---

## 3. Prior art

What each system is, and what this design takes from it. Licences and attribution are in §22.3.

### 3.1 Clarabel

An interior-point solver for (P) in Rust and Julia [Clarabel]. It handles the quadratic objective
directly, embeds the problem homogeneously so that infeasibility is detected, supports the
nonnegative, second-order, semidefinite, exponential, power and generalized power cones, decomposes
sparse semidefinite cones chordally, and is generic in the floating-point type.

**Taken:** the problem form (§0.3); the homogeneous embedding with `P` (§7.1); the quasidefinite KKT
system with static and dynamic regularization and iterative refinement (§7.3), with its published
default magnitudes as starting values; the two-tier tolerances, full and reduced (§6.6);
equilibration with bounded scaling factors (§6.4). It is the **primary reference implementation**
for §7 and the first comparison target in §17.

### 3.2 OSQP

An ADMM solver for `minimize ½xᵀPx + qᵀx subject to l ≤ Ax ≤ u` [OSQP]. Each iteration solves one
quasidefinite system whose matrix does not change, so it is factored once; `ρ` is adapted from the
ratio of the residuals; infeasibility is detected from the differences of successive iterates
[Banjac19]; a polishing step guesses the active set and solves one more system for a high-accuracy
solution.

**Taken:** the algorithm of §8.1 whole, including termination relative to the magnitudes of the
terms in each residual, `ρ` adaptation, polishing, warm starting and factorization reuse across
parametric solves. Its `l ≤ Ax ≤ u` form is kept as a first-class cone (the box, §5.3) so that
range constraints are not doubled.

### 3.3 SCS

An operator-splitting solver for (P) over a wide set of cones [SCS16, SCS21]. Version 3 applies
Douglas–Rachford splitting to a homogeneous embedding of the problem as a linear complementarity
problem, which handles `P` and returns certificates; Anderson acceleration [AA20] speeds up the
fixed-point iteration; the linear system is solved directly (factor once) or by conjugate gradients.

**Taken:** the algorithm of §8.2; the cone projections; the indirect (matrix-free) variant as the
fallback for problems whose factorization does not fit in memory.

### 3.4 HiGHS

LP, convex QP and MIP [HiGHS]. For LP it has a dual revised simplex (the default), a primal simplex,
two interior-point solvers (IPX, with basis preconditioning and conjugate gradients [IPX]; HiPO,
with direct factorization of the augmented or normal equations [HiPO]) and PDLP. Interior-point
solutions are crossed over to a basic solution. Its documentation states that PDLP on a CPU is
unlikely to be competitive with interior-point or simplex, and that hot starts are possible only
with simplex.

**Taken:** the dual revised simplex as the LP method for warm starts and basic solutions (§10.5);
crossover (§10.6); the choice between augmented system and normal equations as something the solver
decides per problem (§7.3); the placement of PDLP as a method for scale, not a default (§11.3).
HiGHS's MIP solver is the model for §13.

### 3.5 CVXPY

A modelling language [CVXPY]: DCP analysis [DCP], reduction to a cone program through a chain of
rewritings [CVXPYRewriting], and a solver chosen by capability. Its documentation's table of which
solver supports which cone is the capability model of §11.2. It chooses "the most specialized
solver" for a problem class. Parametrized problems that follow DPP are canonicalized once and
re-solved quickly [DPP].

**Taken:** the DCP ruleset and atom library (§12.3); canonicalization by graph implementations
(§12.6); DPP, checked once at `compile` (§12.7, D29); solver capability as data (§11.2). **Not
taken:** the runtime-only analysis. §12 moves it into types and keeps a runtime check as the
fallback.

### 3.6 What MOSEK does for robustness

MOSEK is closed source. This section rests on its documentation and its authors' papers (§22.2,
"MOSEK"), and attributes nothing to it beyond them.

1. **The homogeneous self-dual model.** MOSEK does not solve the problem directly; it finds a
   solution of a homogeneous model in `(x, y, s, τ, κ)` whose solutions satisfy `τκ = 0`. If
   `τ > 0`, the scaled point is optimal; if `κ > 0`, it is a certificate of primal or dual
   infeasibility [AndersenHSD, AA00]. There is no phase one, no big-M, and no failure mode in which
   an infeasible problem simply fails to converge. The conic and convex versions are [ART03] and
   [AY98, AY99]; the certificates are studied in [Andersen00, Andersen01].
2. **Feasibility and optimality arrive together.** In the homogeneous algorithm the primal residual,
   dual residual and complementarity gap decrease at the same rate [AndersenHSD]. The documentation
   draws the consequence: stopping early gives a point that is neither feasible nor optimal, and
   relaxing one tolerance alone achieves little.
3. **Termination is relative, and certificates are normalized.** Feasibility is measured against
   `1 + ‖b‖∞` and `1 + ‖c‖∞`, the gap against the objective's magnitude, and an infeasibility
   certificate must be small *relative to its own objective value* [MosekDoc §13.2–13.3]. So a
   reported certificate is one that a third party can check.
4. **A second chance at the end.** If the optimizer stalls, it tests the best iterate against the
   same criteria with every tolerance multiplied by a "near" factor; if that passes, the solution
   is still reported as optimal, and otherwise the status is unknown [MosekDoc §13.3]. A stall is
   therefore not a failure, and an unknown status is reported as such.
5. **Presolve.** Redundant constraints and fixed variables are removed [AA95]; an *eliminator*
   substitutes out free and implied-free variables; a *linear dependency checker* removes dependent
   equalities [Andersen95], which otherwise make the linear systems singular. Each can be switched
   off, and the documentation is frank that the eliminator occasionally makes a problem harder and
   that presolve tolerances can produce a false infeasibility on a badly posed model.
6. **The dualizer.** Presolve chooses, by heuristics, whether to solve the primal or the dual of a
   linear or conic problem (not a semidefinite one), and the user can override it [MosekDoc §13.1].
7. **Scaling, with a stated caveat.** Rows and columns are scaled when the data is badly scaled.
   Termination is tested on the scaled problem, so a solution can violate the original problem's
   tolerances after unscaling [MosekDoc §13.1].
8. **Linear algebra.** Dense columns are handled apart from the sparse factorization [KDA96].
9. **Symmetric cones:** Nesterov–Todd scaling, a Mehrotra-type predictor–corrector adapted to the
   cones, and linear algebra that exploits the structure of the second-order cone [ART03].
10. **Nonsymmetric cones:** a primal–dual scaling after Tunçel and a higher-order corrector, so that
    the exponential and power cones are solved with nearly the reliability of the symmetric ones
    [DA22], with a complexity analysis in [BD22].
11. **Ill-posed problems.** What a self-dual embedding returns when neither a solution nor a
    certificate exists is characterized through facial reduction in [PFA17].
12. **Basis identification.** After the interior-point method, an optimal basis is constructed and
    cleaned up by simplex [AY96, Andersen99]. A basic solution is often more accurate than the
    interior one, and it can warm-start a simplex.
13. **Simplex set-backs.** The simplex optimizers count numerically unexpected events (singular
    bases, lost feasibility, stalling) and abort past a limit, with documented remedies
    [MosekDoc §13.2].
14. **Diagnostics.** The log reports the range of the data's magnitudes; the documentation tells
    modellers not to use large numbers for infinity, to avoid near-dependent constraints and
    ill-posed feasible sets, and to compare the results of different optimizers, forms and thread
    counts [MosekDoc "numerical issues"].

**What this design takes from that list**, by number: the embedding (1, §7.1); one coupled
tolerance preset instead of independent knobs (2, §6.6); relative termination and normalized
certificates (3, §6.6); the reduced-tolerance second chance and an honest unknown (4, §6.6);
presolve with the eliminator off by default until it is shown not to hurt, and a dependency check
always on (5, §6.2); a dualizer (6, §6.3). **Item 7 is where this design departs:** termination is
decided in the original space by the verifier, and a solver that satisfied its scaled test but not
the original one is continued with tighter internal tolerances (§6.6). Dense columns (8, §7.3);
NT scaling (9, §7.2); the Dahl–Andersen scaling and corrector (10, §7.2); a `Stalled` outcome that
says which of the ill-posed cases the iterates indicate (11, §5.4); crossover (12, §10.6); set-back
counting generalized to every solver as the trigger for fallback (13, §6.7); a problem analyzer that
runs before every solve and returns warnings as data (14, §6.1).

### 3.7 Primal

PrimalSolver [Primal] is a general solver in C99 that depends only on `libc` and `libm`. It is
licensed under Apache-2.0 and has one author. Its API is modelled on MOSEK's environment and task,
and it has Python and Julia (JuMP) bindings. It reads MPS, CPLEX LP, OPF and CBF. The repository
started in September 2026, and the revision read here (`9a7d987`, 2026-12-03) has about 72,000
lines of C, a test program with about 1,500 numbered cases and 171 examples that check their own
results. Its algorithm guide (`algorithms/`) is the most useful part to read: each chapter
describes a method, measures it against the code at a stated revision and lists its failure modes.
Some benchmark and research notes are in Italian.

**Coverage.** Primal covers more problem classes than this design. It solves LP, convex QP and
QCQP (each quadratic encoded as a rotated cone), SOCP, SDP, exponential and power cones, MILP,
MIQP, and mixed-integer conic problems, including integer variables with PSD constraints. It also
has disjunctive constraints, SOS1/SOS2, and semi-continuous and semi-integer variables. §13 covers
the same list. This design adds what Primal lacks: first-order and
splitting solvers (§8), smooth and oracle problems (§9), chordal decomposition (§7.3),
parametric sessions (§11.4) and a modelling language (§12).

**How it is built.**

1. **First-match dispatch on model contents** (`opt_routes`). Integers or SOS go to branch and
   bound. PSD blocks go to an NT interior point, then to a tangent-cut outer approximation if that
   fails. Quadratic rows become rotated cones. Exponential and power cones go to a native-barrier
   interior point, and SOC to its own interior point. Everything else follows the LP/QP path. Size
   thresholds then choose the engine. For an LP, that is a dense tableau simplex, a dense IPM or a
   sparse normal-equations IPM. For a QP with `n > 150` and `m ≤ 600`, it is a sparse augmented
   KKT; otherwise a dense one.
2. **The general routes are not homogeneous.** A homogeneous self-dual embedding exists only for
   PSD and scalar blocks, is off by default, and is described as experimental. When a conic route
   ends without a point, the infeasibility verdict comes from two LP relaxations. One contains the
   cones, and its infeasibility proves the model's. The other lies inside the cones, and a recession
   direction of it proves the model unbounded. The tableau simplex is the only engine that produces
   its own Farkas or recession vector. The interior-point routes offer their last iterate as a
   candidate.
3. **Many recognizers for narrow structures.** Fixed-diagonal SDPs are solved in closed form with a
   measured certificate, and graph theta problems by an independent set and a clique partition.
   Some binary moment SDPs have rank-one dual certificates, and 2×2 PSD blocks with shared diagonals
   reduce to an LP. Exponential epigraphs with fixed scales over up to 64 free variables get a
   reduced Newton method, and some power-cone losses reduce to LP. The README describes others.
4. **Every published certificate is measured** (`ray_publish`). A candidate is scaled to
   `max|·| = 1` and tested against tolerances relative to the column sums of `|A|` and to `‖b‖₁`.
   A dual ray is tested again on the user's own rows and bounds, after presolve. A status that names
   a certificate is reported only with its vector. When a verdict has no vector, the solution
   status stays `UNKNOWN`, and the verdict can be read only as a problem status.
5. **Scaling uses powers of two.** Four passes of row-then-column RMS equilibration round each
   factor to `2^k`, with `|k| ≤ 24`. Scaling and unscaling are therefore exact, and a test checks
   that every scaled entry equals `rᵢ dⱼ aᵢⱼ` bit for bit. Termination is tested on the scaled
   problem (§3.6 item 7).
6. **Each reduced solve is checked against the unreduced system.** After eliminating bound rows or
   condensing a QP, the solve is checked against the full equations to `10⁻⁹`, and the full system
   is refactored if the check fails. A refinement round is kept only if it lowers the residual.
7. **Testing** runs the whole suite at `-O0` to `-O3`, without FMA contraction, and under
   ASan/UBSan. The notes record failures that appeared in only one of these builds.

Its notes record defects that §6 is designed to prevent, which supports that design:

- Presolve negated no right-hand sides, so some rows reached the engine with `b < 0`. This gave
  wrong `OPTIMAL` answers on 8 of 20,000 random feasible LPs.
- Bound tightening derived bounds that the engine then proved infeasible. The Farkas vector was
  published although it certified the derived problem, not the user's.
- The native SDP route published a correct internal dual but left the scalar reduced costs at
  zero. Through the public getters, the published stationarity violation was about 6.
- An embedding's residuals included the terms proportional to `θ`. A point satisfied them while
  its residual on the original problem was `4.4·10⁻⁸`.

Each defect is a claim that was not measured on the original problem as the user receives it.

**Taken:**

- **The rank test for dependent equalities includes the right-hand side.** Primal's notes show that
  a test on `A` alone discards a contradiction such as `x = 2` and `2x = 5`. The dependency check
  of §6.2 therefore tests rank on `[A | b]`. A row that is dependent in `A` but not in `[A | b]`
  makes the problem infeasible, and its certificate is checked like any other.
- **The verifier measures the published `Outcome`.** It reads the record the user receives, not the
  solver's internal state, so the reduced-cost defect above cannot recur (§6.6).
- **Ruiz factors are rounded to powers of two** in §6.4, so scaling and unscaling are exact.
- **Its worked examples and measured traces become regression cases.** The infeasible and
  unbounded LP, SOC and SDP examples in its `certificates.md` have hand-checked certificates, and
  the presolve examples above have known answers. They go into the corpus of §16.3.
- **Its benchmark harness lessons** (§17.3).

**Not taken:**

- **Dispatch by model contents and size thresholds.** §11 selects solvers from declared
  capabilities and the exact cost of the symbolic factorization.
- **Narrow recognizers as a route to speed.** The largest gains in Primal's tables come from them.
  Its own timeout recheck records `theta1` falling from 4.76 s to 1.1 ms and `LogExpCR-n20-m400`
  from 2.57 s to 3.1 ms when a dedicated path was added. §10 admits a specialized solver only for
  a structure that users write. The verifier would catch a recognizer's wrong answer, but each
  recognizer adds code to maintain and test, and it helps only problems of its exact shape.
- **Infeasibility through outer approximations and tangent cuts.** The embedding (§7.1) gives a
  certificate as part of the solve. The relaxation tests of item 2 are noted for §21.8 as a
  diagnostic for `Stalled` outcomes. Their logic is sound because each test is chosen so that its
  answer is a statement about the model.
- **Behaviour switched by environment variables** (`GMB_*`). Settings are typed values (§11.4).

### 3.8 Nonlinear, global and black-box solvers

The prior art of §14. This subsection is from memory and is checked in PLAN M16.1 (§22.5).

- **Ipopt** [Ipopt]: a primal-dual interior-point method for NLP with a filter line search, inertia
  correction by regularizing the Hessian block, a feasibility restoration phase and second-order
  corrections. *Taken:* the algorithm of §14.6 whole, with its published default parameters as
  starting values (§22.3 item 4). *Not taken:* its dependence on an external sparse indefinite
  solver (MA27, MA57, MUMPS). A Haskell factorization with pivoting, written from the papers
  [DuffReid83, MA57], stands in for it (§4.3, D28).
- **SNOPT** [SNOPT]: SQP with a limited-memory quasi-Newton Hessian, efficient when there are few
  degrees of freedom and when solves are warm-started. *Taken:* SQP as the second NLP method, for
  small problems and parametric sequences.
- **MINPACK and Ceres**: Levenberg–Marquardt with Moré's scaling [More78] (MINPACK); robust losses,
  sparse Jacobians and bundle-adjustment structure (Ceres). *Taken:* §14.6's least squares, with
  the robust-loss correction of [Triggs00].
- **BARON, Couenne and SCIP** [TawarmalaniSahinidis05, Belotti09, Vigerske18]: spatial branch and
  bound over factorable expressions, with bound tightening, polyhedral relaxations of nonconvex
  terms and convexity detection. *Taken:* the architecture of §14.8, built on §13's search.
- **DCCP** [ShenDCCP]: the convex–concave procedure for CVXPY. *Taken:* §14.7. Here the
  difference-of-convex split is checked by types (§15.13).
- **BoTorch and Ax** [BoTorch]: Bayesian optimization with Monte Carlo acquisition functions, log
  expected improvement [Ament23], and lengthscale priors that make standard GPs work in higher
  dimensions [Hvarfner24]. *Taken:* the defaults of §14.9. *Not taken:* PyTorch's automatic
  differentiation. Gradients of the acquisition functions are written by hand and tested against
  finite differences.
- **pycma** [Hansen16] and **PRIMA** (Powell's methods): the references for §14.9's
  derivative-free methods.
- **NLopt**: a collection of local and global derivative-free and gradient methods behind one API.
  *Not taken:* algorithms selected only by name. Here a plan chooses, and each method's claim is
  typed.

### 3.9 Others consulted

ECOS [ECOS] (the sparse expansion of the second-order cone in the KKT matrix; the exponential cone
in a small solver), CVXOPT [CVXOPT] (Nesterov–Todd scalings in code-ready form), QDLDL [OSQP] (the
LDLᵀ of §4.3), COSMO [COSMO] (chordal decomposition with clique merging), Hypatia [Hypatia] (generic
cones through barrier oracles, §21.6), PDLP [PDLP, PDLP25] and cuPDLPx [cuPDLPx] (§8.3), QPALM,
ProxQP, PIQP and DAQP [QPALM, ProxQP, PIQP, DAQP] (§10.1, §21.7), Ipopt [Ipopt] (inertia correction).
On Hackage there is no conic solver, DCP language or sparse LDLᵀ. `optimization` and
`numeric-optimization` cover unconstrained smooth methods, and the latter wraps L-BFGS in C; neither
is a dependency.

---

## 4. `nesterov-linalg` — the kernels

### 4.1 Representations

- **Vectors** are `Data.Vector.Storable.Vector Double`, and mutable workspaces their `MVector`
  (D8). Storable, not unboxed or `PrimArray`, because the memory is pinned: a BLAS or CHOLMOD
  backend (D-deferred-1) can then take a pointer without a copy.
- **Sparse matrices** are compressed sparse column: `colPtr`, `rowIdx`, `values`, with sorted row
  indices and no duplicates, guaranteed by the constructor. Symmetric matrices store the upper
  triangle. A builder turns triplets into CSC and sums duplicates.
- **Dimensions are phantom indices where it is cheap** (§15.3): `Csc r c`, `Vec n`, with `r`, `c`
  and `n` type-level tags introduced by a rank-2 `withProblem`, so that `A x` with a wrong-length `x`
  is a type error inside the library. The public API is untagged and validated once (§5.1).
- **Linear operators.** `LinOp` is a record of `apply`, `applyTranspose` and dimensions, in `ST`,
  writing into a caller's buffer. CSC matrices, scaled matrices and user-supplied operators are all
  `LinOp`s, which is what the matrix-free solvers take (§8.2, §8.3).

### 4.2 Ordering and symbolic analysis

Approximate minimum degree [AMD] on the pattern of the KKT matrix, with dense rows removed first and
ordered last. Then the elimination tree and the row and column counts of `L` [DavisBook ch. 4]. The
column counts give `nnz(L)` and the flop count *before any numeric work*, and the largest row count
gives the shift of the convexity test (§5.1). The two can differ by a factor of `n`: an arrow matrix
with its dense row ordered last has a row of `n` nonzeros and no column of more than two. The front
end uses `nnz(L)` and the flop count to decide whether a direct method fits in the memory budget
(§11.3), which makes automatic selection cheap and exact where other systems guess from `n` and
`nnz(A)`.

### 4.3 LDLᵀ for quasidefinite matrices

A symmetric matrix `[[H, Aᵀ], [A, −G]]` with `H`, `G` positive definite is quasidefinite: it has an
LDLᵀ factorization with diagonal `D` for *every* symmetric permutation, so the ordering can be
chosen for sparsity alone and no numerical pivoting is needed [Vanderbei95]. The factorization is
QDLDL's up-looking algorithm (§22.3), over the elimination tree, with:

- **Known signs.** The caller passes the expected sign of each pivot (`+` for the `H` block, `−`
  for the `G` block). Factorization never fails; a pivot of the wrong sign or of magnitude below a
  threshold is replaced by `±δ` and counted (dynamic regularization, §7.3).
- **Refactorization in place.** The symbolic structure is computed once per pattern. A numeric
  refactorization with new values writes into the same arrays and allocates nothing.
- **Partial refactorization.** When only some columns change (the `G` block between interior-point
  iterations, `ρ` in ADMM), only their descendants in the elimination tree are recomputed.
- **Inertia mode** (D24). A pivot of the wrong sign or below the threshold is not replaced: the
  factorization stops and reports it. When every pivot has its expected sign, Sylvester's law of
  inertia makes the inertia exactly `(n, m, 0)`. This is a test, not a factorization of an
  indefinite matrix. Without pivoting it fails on matrices whose inertia is right but whose leading
  minors under the ordering are not: a constraint row ordered before its columns has a zero pivot
  when `δ_c = 0`, which growing `δ_w` never changes; and it needs the Hessian block positive
  definite on all of `ℝⁿ`, not only on the null space of the constraints. So it answers only "is
  this matrix quasidefinite with these signs". On a KKT matrix that is not a test of `P ⪰ 0`,
  since the constraints' Schur complement adds curvature; the convexity test of §5.1 (D30) runs it
  on `P` alone, shifted, with every sign `+` and a threshold of zero. Nonconvex problems use the
  factorization below.
- **Symmetric indefinite factorization with pivoting** (D28). A multifrontal LDLᵀ with `1×1` and
  `2×2` Bunch–Kaufman pivots under threshold partial pivoting, over the static ordering of §4.2; a
  pivot that fails the threshold is delayed to the parent front [DuffReid83, MA57]. It gives the
  exact inertia of any symmetric matrix, including one with a zero `(2,2)` block, so it is what the
  NLP interior-point method (§14.6) and the second-order verifier (§14.4) use. Its workspace is
  allocated once per pattern with a reserve for delayed pivots, and a numeric refactorization runs
  in place while the reserve holds; exceeding it is a set-back that reallocates once. Dense fronts
  use the dense Bunch–Kaufman of §4.4.

Triangular solves, and **iterative refinement** against the unregularized matrix with a stalling
test: refinement stops when the residual norm stops falling by a set factor, not only at an
iteration cap. The refined residual norm is returned, so the caller knows how good its direction is.

A supernodal factorization, which makes a factorization fast on problems with dense fronts, is
D-deferred-3.

### 4.4 Dense kernels

For semidefinite cones and small dense problems: Cholesky, LDLᵀ with Bunch–Kaufman pivoting, QR by
Householder reflections, the symmetric eigendecomposition (tridiagonalization, then implicit QL)
[GVL], and the singular value decomposition of a general square matrix by one-sided Jacobi [GVL
§8.6]. The SVD is needed directly: the Nesterov–Todd scaling of a `Psd` block (§7.2) takes the SVD
of `L₂ᵀL₁`, and forming `L₁ᵀL₂L₂ᵀL₁` for the eigendecomposition instead would square its condition
number, which grows like `μ⁻¹` near the boundary of the cone; `sigmaMax` and `nuclearNorm` (§12.3)
also need singular values. One-sided Jacobi computes small singular values to high relative
accuracy. These are written for matrices of dimension up to a few hundred. LAPACK for larger ones is
part of D-deferred-1.

### 4.5 Krylov methods

Conjugate gradients with a diagonal preconditioner for the reduced system `P + σI + ρAᵀA`, MINRES
for the indefinite KKT system, and LSQR/LSMR [LSQR, LSMR] for least squares. Each takes a `LinOp`,
a tolerance that the outer solver tightens as it converges, and a warm start.

### 4.6 Rules for kernel code

1. A kernel takes its workspace as an argument and allocates nothing. Each has a `tasty-bench`
   benchmark, and the CI gate (§2.8 step 8) fails the build if it starts allocating.
2. Monomorphic in `Double`. Genericity in the scalar is D-deferred-4.
3. No type-class dispatch in an inner loop. Cones are a sum type matched once per block (§5.3).
4. Deterministic: sums are taken in index order, and there is no parallelism, so results are
   reproducible bit for bit (§16.3 depends on this).
5. Non-finite values are detected at the kernel's exit (one pass), reported as a value, and never
   propagated into an iterate.

---

## 5. Problem forms

### 5.1 The conic form

```haskell
data Problem (space :: Space) = Problem    -- 'Original or 'Working (§6.5)
  { p     :: SymCsc          -- upper triangle; may be empty
  , q     :: Vector Double
  , a     :: Csc
  , b     :: Vector Double
  , cones :: [Cone]          -- dimensions sum to the rows of a
  , offset :: Double         -- the objective's constant term
  , sense  :: Sense          -- whose objective the outcome reports (below)
  , replacements :: [Replacement]   -- what the infinite-bound rule changed (below)
  , structure :: Structure          -- what the builder knows and the data no longer shows (below)
  , convex    :: ConvexityTest      -- the convexity test of p, lazy, run at most once (below)
  }

data Structure = Structure
  { leastSquares :: Maybe LeastSquares   -- P = DᵀD and q = −Dᵀy + c, from (D, y) kept unmultiplied
  , lasso        :: Maybe Lasso          -- an ℓ₁ or elastic-net term, by its epigraph columns
  , squares      :: Maybe [Square]       -- P = Σₖ wₖQₖ, each wₖ ≥ 0 and Qₖ ⪰ 0 (below)
  }

data Square = Gram Double Csc            -- w and D, for w·DᵀD
            | Weighted Double PsdMatrix  -- w and Q, for w·Q

data Sense = Minimize | Maximize

mkProblem :: ProblemData -> Either ProblemError (Problem, [Replacement])
```

**The objective's constant and sense.** The problem solved is always
`minimize ½xᵀPx + qᵀx + offset`. A maximization is stored negated, `P`, `q` and `offset` together,
with `sense = Maximize`, and `Nesterov.Verify` reports a `Solution`'s objective values as
`−(½xᵀPx + qᵀx + offset)` and `−(…)` of the dual, so the user reads the value of what they
maximized. The negation is the builder's (a reader, the canonicalizer, or a user who fills
`ProblemData`): `mkProblem` never negates, and an `Update` (§11.4) of `P`, `q` or `offset` carries
the stored, negated values. The Haddock of `sense` and of `Update` says so, because a caller who
updates `q` in the sense of the maximization would get the optimum of another problem; `maximizing`
(§11.4) does the negation for them. Every source
of a problem needs these: the MPS and QPS readers (the objective row's `RHS` entry, whose negation
is the constant, and `OBJSENSE MAX`), CBF's `OBJBCOORD`, the `.qplib` converter's `b₀` and
`maximize` (§17.2), `maximize` in the modelling language (§12.6) and the constants of §12.7 and
§14.10. Solvers never see either field: the constant does not move the minimizer, and the stack of
§6.5 carries both through, each reduction's `Inverse` restoring whatever it takes out of the
objective (a fixed column's `qⱼvⱼ`, the dualizer's `b_xᵀD_x⁻¹q_c`), so the objective values `verify`
computes in the original space include `offset`. The gap of §6.6 is a difference in which `offset`
cancels, and its scale is measured without it, so a large constant cannot loosen the test.

`Problem`'s constructor is not exported. `mkProblem` checks dimensions; that every value is finite
except the bounds of `Box` cones, which may be `±∞`; that `P`'s storage is upper-triangular; that
the cone dimensions cover the rows; and that every cone's parameters are valid: for `Box` (§5.3), a
constant `t` row and, for every `i`, `lᵢ < +∞`, `uᵢ > −∞` and `lᵢ ≤ uᵢ`; `0 < α < 1` for `Power α`;
and for `GenPower α k` an `α` with positive entries summing to one and `k ≥ 1`. The `Box` bounds are
checked after the infinite-bound rule below has replaced them. In IEEE arithmetic `+∞ ≤ +∞` holds,
so `lᵢ ≤ uᵢ` alone would accept `lᵢ = uᵢ = +∞`, a side that no finite `v` meets, and §5.3's "an
infinite side imposes nothing" would then turn an impossible bound into no bound.

A `Box` bound whose magnitude is at least `infinityBound`, a field of `ProblemData` (default `10²⁰`,
the convention of MPS files and of MOSEK, §3.6 item 14), is read as infinite with its sign. The
rule also covers a variable bound written as a row, a `NonNeg` row with a single nonzero `a`, which
says `x ≤ b/a` or `x ≥ b/a` by the sign of `a`; there the bound is `b/a`. Either way the result
depends on the side:

- on the loose side, an upper bound of at least `infinityBound` or a lower bound of at most
  `−infinityBound`, the bound becomes `±∞` and bounds nothing; a `NonNeg` row is dropped;
- on the other side, a lower bound of at least `infinityBound` or an upper bound of at most
  `−infinityBound`, no finite `x` meets it, and `mkProblem` returns a `ProblemError`. For a `Box`
  this is the check above, `lᵢ < +∞` or `uᵢ > −∞`, so the same bound fails the same way whether it
  was written as a `Box` row or as a `NonNeg` row.

Each replacement is returned beside the problem, so it is never silent, and is also kept in the
problem's `replacements` field, which the transformations of §6.5 carry through unchanged. The
analysis (§6.1) reports them and the `Report` returned with every outcome lists them (§5.4), because
the outcome is about the problem as replaced; both read them from the `Problem` they are given.
Setting `infinityBound` to `∞` turns the rule off. After `mkProblem`, no solver re-validates.

**Structure.** Multiplying out `P = DᵀD` and `q = −Dᵀy` squares `D`'s condition number and loses
`(D, y)`, which the solvers of §10.3 and §10.4 need: QR, the augmented system, LSMR, Lawson–Hanson
and coordinate descent all work on `D`. So a builder that knows the objective is
`½‖Dx − y‖₂² + cᵀx`, the modelling language (§12.6) or the `lsq` constructor below, passes `D`, `y`
and `c` in `ProblemData`, and `mkProblem` forms `P` and `q` from them, so the two cannot disagree.
`Structure` is a hint, never needed for correctness: every solver can ignore it and use `P` and `q`.
The transformations of §6.5 carry it when they map it exactly and drop it otherwise, so it is never
wrong. Scaling with column factors `C` and objective scalar `σ` gives
`q̂ = σCq = −(√σ·DC)ᵀ(√σ·y) + σCc`, so it multiplies `D`'s columns and `c`'s entries by the column
factors, `D` and `y` by `√σ`, and `c` by `σ`; `σ` is therefore rounded to an even power of two
while `structure` is present. Presolve's removal of a column `j` fixed at `v` deletes column `j` of
`D` and of `c` and replaces `y` by `y − v·D_j`, since `Dx − y` must keep its value. A
transformation that drops `structure` says so in the `Report`. A problem built without it is
classified from `P` alone and gets no least-squares solver.

**Convexity of `P`** is not assumed, and it is tested on `P` itself (D30). The KKT matrix of a
solver cannot test it: its inertia is `(n, m, 0)` exactly when `P + AᵀG⁻¹A ≻ 0` with `G` the
`(2,2)` block, and the constraint term adds positive curvature as large as `‖A‖²/‖G‖`. On
`minimize −½x² + x` subject to `x ≥ 0`, whose infimum is `−∞`, every iterate's KKT matrix has
inertia `(1, 1, 0)` once `H + ε < 1`, regularization masks a negative `P` of size up to `ε`, and
ADMM's `σI + ρAᵀA` and the matrix-free methods never factor `P` at all. And at the point
`(x, s, z) = (0, 0, 1)` every test of §6.6 holds exactly. So `convexity :: SymCsc -> Convexity`
(in `Nesterov.Convexity`, which is not a solver module) runs three tests, in order:

1. every diagonal entry `Pᵢᵢ ≥ 0`;
2. every row `i` with `Pᵢᵢ = 0` is zero, as it is in any positive semidefinite matrix, so the
   support `S` of `P` is the set of rows with `Pᵢᵢ > 0`; an LP has `S = ∅` and passes here;
3. an LDLᵀ of `P_SS + δ·diag(P_SS)` with every expected sign `+`, in the inertia mode of §4.3 with
   a pivot threshold of zero, over an AMD ordering of `P_SS` alone. The shift is relative to each
   diagonal entry, so the test is that of the unit-diagonal matrix `H = T⁻¹P_SS T⁻¹`,
   `T = diag(√Pᵢᵢ)`, and does not depend on the scaling of the variables. A uniform
   `δ · maxᵢ Pᵢᵢ` would: beside an entry `10²⁰` it is about `10⁴`, and hides the indefinite block
   `[[1, 2], [2, 1]]`. With `c` the largest number of nonzeros in a row of `L` (§4.2) and
   `u_mach = 2⁻⁵³` the unit roundoff, `δ = 2(c + 2) · n_S · u_mach` is twice a bound on the
   factorization's backward error on `H`, valid while `(c + 2) · n_S · u_mach < 1/6`. The bound
   adapts Theorems 10.3, 10.5 and 10.7 of [Higham02], which are for a dense `RᵀR`, to the sparse
   up-looking LDLᵀ of §4.3: row `i` of `L` takes part in at most `c` subtractions, and the
   reciprocal pivot adds two roundings, so `γ_{c+2}` takes the place of `γ_{n+1}`. The test
   succeeds when `P_SS` is positive semidefinite (singular included) and fails when
   `λ_min(H) < −2δ`; between the two it may do either, so a pass proves
   `P_SS ⪰ −2δ·diag(P_SS)`, convexity up to a relative change of `2δ` in `P`'s diagonal. Test 3
   runs only when `δ ≤ 10⁻⁸`, the `ε` of `High` (§6.6), and the result is `Unproved` otherwise
   (below).

The theorems exclude underflow and overflow, so test 3 factors a scaled copy: entry `(i, j)` of
`P_SS` times `2^(−eᵢ−eⱼ)`, applied as one exponent change, with `eᵢ` chosen so that the scaled
diagonal lies in `[½, 2)`. This is exact except for an entry that underflows, which is then
negligible beside `δ`. An entry that overflows has `|Hᵢⱼ| > 1`, which no positive semidefinite matrix
allows, so it is `Nonconvex`. Without the scaling, the singular but convex `10⁻²⁹⁵ · [[1, 1], [1, 1]]`
is refused, because the reciprocal of its second pivot overflows.

**When the shift is too large.** `δ` grows with `c · n_S`, not with the nonzeros of `L`, so a large
`P` with one dense row can make it too large to prove anything useful. An arrow matrix with
`n = 10⁶` and a unit diagonal has `δ ≈ 2.2·10⁻⁴`. With last-row entries that give
`λ_min(P) = −2·10⁻⁴` it would pass test 3, and `x = 0` would be reported `Solved` for
`min ½xᵀPx`, which is unbounded below. So above the limit `δ ≤ 10⁻⁸`, which is
`(c + 2) · n_S` of about `4.5·10⁷`, test 3 is not run, and `P` is `Unproved`. The limit is a fixed
constant, not a setting, and does not follow the accuracy preset, so a verdict never changes with the
tolerances. It is well inside the range where the error bound is valid. A dense `P` stays under it up
to `n_S` of about 6,700. `c` and `n_S` come from the symbolic analysis, so the limit is checked before
any numeric work. A bound taken entry by entry from the row counts might give a smaller `δ` and prove
more matrices, but it needs its own derivation.

**A `P` that was multiplied out.** `δ` covers the rounding of the factorization, not rounding already
in `P`. A caller who forms `DᵀD` in `Double` from a `D` with `m` rows puts an error of up to about
`m · u_mach` into each entry of `H`, and when `D` is rank-deficient that can make `P` indefinite by
more than `δ` allows: with two proportional columns, refusals begin at about a thousand rows. The
test then refuses a `P` that is, as stored, slightly nonconvex. `δ` is not raised for this, because `m`
cannot be read from `P` and a larger shift would hide real negative curvature. The error names the
remedy, which is to pass `D` itself through `lsq`.

A `structure` with `leastSquares` (above) proves `P = DᵀD` and skips the test. The result is the
problem's `convex` field, a lazy one, which `mkProblem` fills with `convexity p` and an `update`
(§11.4) refills only when it changes `P`. No caller can set it, since `Problem`'s constructor is not
exported. The front end reads it before setup, so a nonconvex `P` is `Refused NonconvexObjective`
(§5.4), a `SetupError`, and no solver runs, and `Nesterov.Verify` reads it before it returns
`Solved` (§6.6), whether or not the front end did. The two certificates do not need it: `Px = 0`
makes a dual ray a descent ray of any `P`, and a primal certificate does not involve `P`. The cost
is one factorization of `P`, no more than one of the KKT matrix, paid once per problem and once per
`update` of `P` in a session, not at each `resolve`. In a session, `withSession` returns the same
`SetupError`, and an `update` whose new `P` is nonconvex returns an `UpdateError` and leaves the
session as it was (§11.4).

**Sums of squares.** The modelling language multiplies out `P` itself, as `2w·DᵀD` for
`w *^ quadrance (d !* x ^-^ constant y)`, and adds such terms up (§12.7). The rounding of those
products could make test 3 refuse a model that DCP has proved convex, and its user has no `D` to pass
to `lsq`. So a builder that knows `P` as a sum of squares passes the terms, `squares`, in
`ProblemData` in place of `P`. `mkProblem` checks that every weight is finite and nonnegative, a
`ProblemError` otherwise, and forms `P` from the terms, so the two cannot disagree. A `PsdMatrix` is
abstract, and only `psdMatrix :: SymCsc -> Maybe PsdMatrix` in `Nesterov.Convexity` makes one, by the
three tests above; it gives `Nothing` when they return `Unproved` too. A `Problem` with `squares` is
therefore convex by construction and skips the test, as with `leastSquares`, at any memory budget.
This does not rest on the canonicalizer: a wrong term from it gives the wrong problem, never a
nonconvex one that is called convex. Only the front end and the verifier read `squares`, both on the
original problem, so the transformations of §6.5 drop it. The stored `P` is still rounded, so
§13.3's safe bounds, which need a proof about the stored matrix, keep their own factorization.

**Over the memory budget.** Rule 9 of §11.3 picks an indirect method because a factorization does
not fit, and test 3 must not then exhaust the memory that the plan saved. So the field, a
`ConvexityTest`, has two parts, each its own lazy field, so that reading the first does not run the
second: the size of the factor `L` and its largest row count `c`, which the symbolic analysis of
`P_SS` predicts in memory proportional to the nonzeros of `P`, and the verdict of `convexity`. Every
reader goes through `convexityWithin :: MemoryBudget -> Problem space -> Convexity`, with

```haskell
data Convexity = Convex | Nonconvex | Unproved WhyUnproved
data WhyUnproved
  = FactorOverBudget Bytes    -- the predicted size of the factor
  | ShiftTooLarge Double      -- δ, above the limit of test 3
```

Tests 1 and 2 need no factor and always run, so they still find `Nonconvex`. Test 3 runs only when
`δ` is within its limit, `Unproved (ShiftTooLarge δ)` otherwise, and the predicted size is within
the budget of the `Settings` (§11.4), `Unproved (FactorOverBudget size)` otherwise. The limit on `δ`
is checked first, since no budget lifts it. The answer depends on the budget and the data, never on
what was evaluated before. `Unproved` does not stop the solve: the solver runs, certificates are
returned as usual, since they do not need convexity, and a point that passes every other test is
`Stopped ConvexityUnproved` (§5.4) with the point as its `BestIterate`, never `Solved` (D19). The
`Report` warns before the solve, with the reason and its number, and names the remedies: a larger
budget, for `FactorOverBudget` only, and for either reason the least-squares form (`lsq`) or
`squares`, whose `structure` proves convexity without a factorization. A mixed-integer search cannot
prune without `Solved` relaxations, so there `Unproved` is `unsolved (Unsupported reason)` (§13.3)
before the first node.

Convenience constructors build (P) from the common forms. They are the only place those forms
exist.

- `lp`: `min cᵀx, Ax = b, l ≤ x ≤ u`.
- `qp`: `min ½xᵀPx + qᵀx, l ≤ Ax ≤ u`, OSQP's form, as one `Box` block whose rows are those of
  `−A` with `b = 0`, so that each row reads `−aᵢ·x + sᵢ = 0`, `sᵢ = aᵢ·x ∈ [lᵢ, uᵢ]`.
- `socp`: `min cᵀx, Ax = b, ‖Gᵢx + hᵢ‖₂ ≤ fᵢᵀx + dᵢ` [BV §4.4.2], as one `SecondOrder` block per
  constraint.
- `lsq`: `min ½‖Dx − y‖₂² + cᵀx` subject to (P)'s constraints, with `D` and `y` kept in
  `structure` (above).
- `sdp`: SDPA's standard form, `min cᵀx, Σᵢ xᵢFᵢ − F₀ ⪰ 0` with block-diagonal `Fᵢ`, as one `Psd`
  block per diagonal block, and one `NonNeg` block for SDPA's diagonal (linear) blocks.

`lp` and the MPS and QPS readers write variable bounds as `Box` rows, never as one `NonNeg` row per
bound, and write them as `qp` does: coefficient `−1`, right-hand side `0`, so that the slack is the
variable itself.

**Bound rows.** A *bound row* is a row of `A` with one nonzero `a` on one variable `x` that is
either a `NonNeg` row or a row of a `Box` block other than its `t` row. It bounds `x` alone. In
(P) the row reads `a·x + s = b`, so the slack is `s = b − a·x`: a `NonNeg` row (`s ≥ 0`) says
`a·x ≤ b`, on one side, and a `Box` row (`lᵢ ≤ s ≤ uᵢ`) says `b − uᵢ ≤ a·x ≤ b − lᵢ`, on one or
both. Four parts of the library recover variable bounds `l ≤ x ≤ u` from them: the dualizer (§6.3),
the LP normal equations (§7.3), the bounded variables of the dual simplex (§10.5) and network
recognition (§10.8). All four use one function,
`variableBounds :: Problem space -> (Vector Double, Vector Double, RowPartition)`, which intersects
the bound rows on each variable, `x ≤ b/a` for a `NonNeg` row and `(b − uᵢ)/a ≤ x ≤ (b − lᵢ)/a` for
a `Box` row, swapping the sides when `a < 0`, and reports which rows it consumed and which remain. A
quotient is rounded when `a` is not a power of two. The rows themselves are not changed: the
verifier checks them in the original space, so the rounding costs accuracy, not correctness. `lp`
writes `a = −1` and `b = 0`, so `x = s ∈ [lᵢ, uᵢ]`, and its bounds are recovered exactly. A test
fixes the signs: `lp` with `x ≥ 0` and a `Box` row built by hand with `a = +1` give the bounds
`[0, ∞)` and `(−∞, 0]`.

### 5.2 The oracle form

```haskell
data Smooth = Smooth
  { dim       :: Int
  , value     :: forall s. MVec s -> ST s (Eval Double)           -- f(x), for line-search trials
  , valueGrad :: forall s. MVec s -> MVec s -> ST s (Eval Double) -- x, gradient out; returns f(x)
  , hessian   :: Maybe HessianOracle             -- explicit, or Hessian-vector products
  }

data Eval a = Ok a | OutOfDomain    -- outside the function's domain: a failed trial, never a NaN

data Composite = Composite { smooth :: Smooth, simple :: Simple }
```

`minimize f(x) + g(x)`, with `f` smooth and convex and `g` a `Simple` term: nothing, a box, or a
function with a known proximal operator (§9.4). The oracle writes into the caller's buffer, so that
a line search evaluating it twenty times allocates nothing. An oracle reports a point outside its
domain as `OutOfDomain`, and the line searches treat it as a failed trial (§14.3). A user's oracle
that returns or writes a non-finite value instead is caught by the one-pass check at the oracle's
exit (§4.6 rule 5) and read as `OutOfDomain`, so a NaN never enters an iterate.

`Smooth` is the unconstrained case of `Nonlinear` (§14.2), which adds constraint functions, the
sparsity of their Jacobian and of the Hessian of the Lagrangian, and declares which derivatives
exist. The methods of §9 accept a nonconvex `f`, and convexity of an oracle cannot be checked
(§21.6), so their claims are always local: `minimize` returns a `LocalOutcome` (§14.4), built by
`Nesterov.Verify` from the first-order condition of `f + g`, which for a convex `f` the user may
read as global. There is no separate `SmoothOutcome`. `LocalOutcome` and its first-order test for
`f + g` come with the oracle form (PLAN M2.8, M7); M16 adds constraints and the second-order test.

### 5.3 Cones

| Cone | Definition | Symmetric | Dual |
| :--- | :--- | :--- | :--- |
| `Zero n` | `{0}ⁿ` (equalities) | — | free |
| `NonNeg n` | `ℝⁿ₊` | yes | self |
| `Box l u` | `{(t, v) : t ≥ 0, t·l ≤ v ≤ t·u}`, with `lᵢ ∈ [−∞, ∞)`, `uᵢ ∈ (−∞, ∞]`; a side at `lᵢ = −∞` or `uᵢ = +∞` imposes nothing | no | closed form |
| `SecondOrder n` | `{(t, v) : ‖v‖₂ ≤ t}` | yes | self |
| `Psd k` | `k×k` positive semidefinite, scaled upper triangle | yes | self |
| `Exponential` | closure of `{(x, y, z) : y·e^{x/y} ≤ z, y > 0}` | no | closed form |
| `Power α` | `{(x, y, z) : x^α y^{1−α} ≥ ‖z‖, x, y ≥ 0}` | no | closed form |
| `GenPower α k` | the power cone with `α ∈ Δ` and `z ∈ ℝᵏ` | no | closed form |

`Cone` is a plain sum type. A product cone is laid out as offsets into one vector, and every cone
operation is a loop over blocks with one `case` per block. Each cone provides, for the solvers that
need it:

| Operation | Used by |
| :--- | :--- |
| degree, the central point, interior tests for `s` and `z` | IPM |
| the scaling update and products with the scaling matrix | IPM (§7.2) |
| the maximum step to the boundary | IPM |
| barrier value, gradient and Hessian product (nonsymmetric cones) | IPM |
| Euclidean projection onto `K`, and onto `K*` by Moreau's identity | ADMM, splitting, the verifier |
| distance to the cone | the verifier (§6.6) |

**The box.** `Box l u`, of dimension `1 + d`, is the closure of `{(t, v) : t > 0, l ≤ v/t ≤ u}`,
SCS's box cone [SCS21]. It is a polyhedral cone, so (D), the gap and the certificates of §5.4 apply
to it unchanged, with `z ∈ K*` and no separate support function. `mkProblem` requires its first
row, the `t` row, to be the constant row (zero in `A`, `1` in `b`), which is the only form `qp`
builds. Then `t = 1` at every feasible point, and `t = τ` in the embedding of §7.1, and each solver
uses that:

- the interior-point method treats the block as two `NonNeg` blocks, `v − τ·l ≥ 0` and
  `τ·u − v ≥ 0`, which are affine in `(x, τ)` and share the rows of `A`; the scaling is diagonal and
  there is no coupled barrier in `t` (§7.2);
- ADMM projects `v` by clamping to `[l, u]` (§8.1);
- scaling leaves the `t` row's factor at `1`, gives each row of `v` its own factor, and scales `l`
  and `u` with it (§6.4).

**The `t` row's dual.** The `t` row has no entries in `A`, so its multiplier `z_t` never enters
`Aᵀz`, and a solver that works on `v` alone (ADMM, PDHG, the simplex methods) never computes it. It
is not free: `(z_t, z_v) ∈ (Box l u)*` says `z_t ≥ Σ_{uᵢ<∞} uᵢ z⁻_{v,i} − Σ_{lᵢ>−∞} lᵢ z⁺_{v,i}`,
with `z⁺ = max(z, 0)` and `z⁻ = max(−z, 0)`, and the gap, through `b_t = 1`, needs equality at an
optimum. `Nesterov.Cone.Box.completeDual` sets `z_t` to that right-hand side, and every solver that
drops the `t` row calls it before it returns a `Claim`, for points and for primal certificates
(before normalizing `bᵀz = −1`, which `z_t` enters), and for each candidate of a polished claim.
A transformation of §6.5 that removes a `Box` block's `v` rows, such as the dualizer's split
(§6.3) or presolve's singleton rows turned into bounds (§6.2), calls it in its `backward` once
those rows' multipliers are restored, so the original-space claim has its `z_t`.
Their `s_t` is `1` for a point and `0` for a dual certificate. A term whose bound is infinite is
left out, never evaluated as `0 · ∞` or `z · ∞`: a multiplier `z_{v,i} > 0` on a side with
`lᵢ = −∞` (or `< 0` with `uᵢ = +∞`), which ADMM's polishing can produce, puts `z` outside `K*`
whatever `z_t` is, and the verifier's `dist(z, K*)` reports it. A test fixes that a `qp` with
`l = 1, u = 2` solved by ADMM passes the gap check.

Projections onto the exponential and power cones have no closed form; they are computed by a
safeguarded Newton iteration on one scalar, to machine precision [SCS16, Parikh14].

### 5.4 Outcomes

A solve returns evidence, not a status code next to arrays that may or may not mean something:

```haskell
data Outcome
  = Solved            Accuracy Solution Measures
  | PrimalInfeasible  Accuracy PrimalCertificate Measures   -- z with Aᵀz = 0, z ∈ K*, bᵀz < 0
  | DualInfeasible    Accuracy DualCertificate Measures     -- x with Px = 0, −Ax ∈ K, qᵀx < 0
  | Stopped           StopReason BestIterate Measures
  | Refused           SetupError                            -- refused before any solve; no point exists

data Accuracy   = Full | Reduced
data StopReason = IterationLimit | TimeLimit | Cancelled | Stalled Indication
                | NumericalFailure | NotConvex | ConvexityUnproved | InsufficientMemory
                | NodeLimit | MinimumWidth | UnboundedRelaxation | Unsupported Reason
```

- A `Solution` holds `x`, `s`, `z` and both objective values, with the problem's `offset` and in
  its `sense` (§5.1). There is no way to read an `x` from an infeasible outcome except by matching
  on `Stopped` and taking the `BestIterate`, whose type says what it is.
- `Measures` are the verifier's numbers in the original space: the three residual norms, the cone
  distances, the gap, and the tolerances they were tested against (§6.6).
- `Stalled` carries what the iterates indicate when neither a solution nor a certificate was
  reached: `τ` and `κ` both tending to zero suggests an ill-posed problem (feasible but with no
  attained optimum, or weakly infeasible [PFA17]).
- `NotConvex` means the verifier was given a point for a `P` that fails the convexity test of §5.1.
  The front end tests before setup and gives `Refused` instead, since it has no point.
  `ConvexityUnproved` means it was not run to the end, because the factorization it needs is over
  the memory budget or its shift would be too large to prove convexity: the point passed every other
  test of §6.6, and its `Measures` say so, but nothing proves that it is optimal.
- `NodeLimit`, `MinimumWidth` and `UnboundedRelaxation` end a search (§13.5, §14.8). `MinimumWidth`
  means every open node is too narrow to branch on further, and `UnboundedRelaxation` that the
  relaxation is unbounded in a direction that no branching removes. `Unsupported` carries the plan's
  reason (§11.3, §14.10) when the library has no solver for the problem, or the problem lacks what
  its solver needs, such as the variable bounds of a global solve (§14.8); only `unsolved` (§13.3)
  gives it.
- `Refused` is the outcome of a solver the user named (§11.3 rule 1, no fallback) whose `setup`
  refused the problem, such as the network simplex on an LP that is not a network, or least squares
  with `c ≠ 0` (§11.3 rule 3). No workspace or iterate exists then, so `Stopped`, which needs a
  `BestIterate`, cannot say it without inventing a point (D19). `refused :: SetupError -> Outcome`
  in `Nesterov.Verify` gives it, as `unsolved` gives `MixedOutcome`'s `Unsupported`, and it claims
  nothing. A nonconvex `P`, found before setup whoever chose the solver, is `Refused` in the same
  way, with the `SetupError` `NonconvexObjective` (§5.1). `LocalOutcome` has the same constructor
  (§14.4).
- Every outcome is returned with a `Report`: the plan (§11.3), each solver run with its iteration
  count and time, the fallbacks taken, the analyzer's warnings (§6.1) and the problem's
  replacements (§5.1). The report is not
  evidence, so it is not part of the outcome: every solve function returns
  `data Result o = Result { outcome :: o, report :: Report }`, which the front end builds around the
  verifier's outcome (§6.6, §15.2).

---

## 6. The robustness layer

Everything here is written once and wraps every solver for the conic form.

### 6.1 Analysis

Before anything else, one pass over the data computes: dimensions and nonzero counts; the range of
magnitudes in `P`, `q`, `A` and `b`, by block; empty, singleton, duplicate and dense rows and
columns; bounds that look like stand-ins for infinity, and the replacements `mkProblem` made (§5.1).
It returns `[Warning]`, each a constructor with its numbers, never a string. The analysis feeds
classification (§11.1), scaling (§6.4) and the report. This is MOSEK's problem analyzer (§3.6 item
14), run always, because the cost is one pass and the alternative is a user who cannot tell a bad
model from a bad solver.

### 6.2 Presolve

Reductions, each with an inverse that restores primal and dual values [AA95, Achterberg20]:

| Reduction | Default |
| :--- | :--- |
| Remove empty rows and columns; detect trivial infeasibility and unboundedness | on |
| Remove fixed variables; turn singleton rows into bounds | on |
| Remove duplicate rows; tighten ranges | on |
| Remove linearly dependent equalities (rank-revealing sparse elimination on `[A \| b]`, so an inconsistent row is found, not dropped; §3.7) [Andersen95] | on |
| Bound tightening and forcing constraints (linear rows only) | on |
| Eliminate free and implied-free column singletons | on |
| The general eliminator (substituting out free variables with more than one entry) | **off** |

Presolve is a list of `Reduction` values pushed on a stack; postsolve pops them. A reduction that
would create fill or a pivot smaller than a tolerance is skipped. A presolve that concludes
infeasibility produces a *certificate in the original space*, checked by the verifier like any
other; if the certificate fails verification, presolve is abandoned and the unpresolved problem is
solved. So a presolve tolerance can cost time but cannot produce a false infeasibility (§3.6 item
5 describes how it can in MOSEK).

The eliminator is off until the benchmarks show it helps without hurting (D-deferred-5).

### 6.3 The dualizer

For problems with linear and second-order cones, the dual of (P) is formed when the estimated
factorization cost of the dual's KKT system is lower, by the symbolic analysis of §4.2 applied to
both. Dualization is one more invertible transformation on the stack. It is not applied to
semidefinite problems, or when `P ≠ 0`.

(P) is already in slack form, so a problem with many more constraints than variables is already in
the cheap orientation: its KKT system has a block-diagonal `H` and an `n × n` reduced block.
Writing the dual `max −bᵀz, Aᵀz + q = 0, z ∈ K*` back into (P)'s form naively adds `m` identity rows
for `z ∈ K*`, so the dual is never smaller in that case. The dualizer therefore strips **variable
cones** on both sides before it compares. A variable cone is a self-dual cone constraint directly
on `x`: a `NonNeg` bound row of §5.1, taken one row at a time whatever the size of its `NonNeg`
block, since a `NonNeg` block's rows are separate cones; or a `SecondOrder` block whose rows are a
signed identity on distinct variables. Bound rows include the `Box` rows that `lp` and the MPS and
QPS readers write for every bounded variable. A `Zero` row is never a variable cone, even on one
variable with coefficient `±1`: `(Zero 1)* = ℝ`, not `Zero 1`, so keeping "the same cone" below
would force its multiplier to `0` and delete the equality. It stays an ordinary row (presolve,
when on, usually removes it first, §6.2). §5.3 has no constructor for the dual of a `Box`, so the
dualizer first splits each `Box` bound row, `a·x + s = b` with `s ∈ [lᵢ, uᵢ]`, into its finite
sides, `a·x ≤ b − lᵢ` and `a·x ≥ b − uᵢ` (§5.1), as one-row `NonNeg` variable cones. A row of a
`Box` block other than its `t` row that is not a bound row has no such split, and a problem with one
is not dualized. That is a row on more than one variable, or a row with no nonzero at all, which
presolve removes (§6.2) but which remains when presolve is off (§11.3).

The dual's variables are the multipliers `z`, one per row. Variable cones are chosen as whole blocks
on disjoint sets of variables: a `NonNeg` bound row, from a `NonNeg` block of any size or split
from a `Box` row, covers its one variable, and a `SecondOrder` block that is a signed identity on
`k` distinct variables covers all `k` at once, with the covered variables `c` ordered as the chosen
blocks' rows list them, so that `D_x` below is diagonal and `D_xᵀ = D_x`. A block whose variables
overlap one already covered is not chosen and stays an ordinary block, its coordinates coupled in
its own cone; a `SecondOrder` block is never split row by row, because its coordinates have no
separate sign constraints. Let `c` be the covered variables and `f` the rest. The multipliers `z_x`
of the chosen blocks appear in rows `c` of the dual's equality `Aᵀz + q = 0` through a block `D_x`
that is invertible on `c` (a signed identity, or the bound rows' coefficients), so they are
eliminated: `z_x = −D_x⁻¹(A_{0,c}ᵀz₀ + q_c + E_cᵀz_e)`, with `z₀` the multipliers of the rows that
are not chosen variable cones and `z_e` those of any second bound on a variable. Their constraint
`z_x ∈ K_x*` becomes, block by block, the same cone on an affine function of `(z₀, z_e)`, which is
right because both kinds are self-dual: one `NonNeg` row per bound row, one `SecondOrder` block per
`SecondOrder` cone. The rows of a `NonNeg` block that are not chosen stay in `z₀` with their own
sign constraint, so a block that mixes bound rows with general inequalities, `A₀x ≤ b₀, x ≥ 0`
written as one `NonNeg` block, is split as a `Box` block is. `z_e` keeps its own sign constraint.
The rows `f` of the equality, `A_{0,f}ᵀz₀ + q_f = 0`, belong to variables with no variable cone
(free variables, or bounded only by `Box` sides at `±∞`, which split into nothing); they are not
eliminated and stay in the dual as one `Zero` block. The dual objective's term `−b_xᵀz_x` becomes a
linear term in `(z₀, z_e)` plus the constant `b_xᵀD_x⁻¹q_c`, which is nonzero whenever a bound is;
the transformation's `Inverse` (§6.5) carries the constant, so objective values and the gap are
those of the original. The dual then has `m₀` variables plus one per variable bounded on both sides,
and `|f|` equality rows, instead of one variable per row of the primal. The comparison can therefore
favour the dual in the case it helps: many variables constrained directly by cones and few other
rows, which is the standard form `Ax = b, x ∈ K`. Tests fix that the dualizer is never chosen for a
problem with `m ≫ n` and no variable cones, and that it is chosen for a standard-form LP with
`n ≫ m` whether it was built by `lp`, with `Box` bound rows, or written with `NonNeg` rows. Property
tests on random LPs and SOCPs with free variables, with `SecondOrder` variable cones that share a
variable with a bound row, and with nonzero bounds require `backward` of the dual's exact solution
to be an exact solution of the primal, with the same objective value (§16.2).

### 6.4 Scaling

Ruiz equilibration [Ruiz01] of the KKT matrix `[[P, Aᵀ], [A, 0]]`: diagonal `D` and `E` with
`P̂ = DPD`, `Â = EAD`, iterated a fixed number of times, with factors clamped to `[10⁻⁴, 10⁴]`, and a
scalar for the objective. `E` must commute with the cone: one factor per second-order, semidefinite,
exponential or power block. A `Box` block keeps a factor of `1` on its `t` row and gets one factor
per row of `v`, with `l` and `u` scaled by the same factors, so its rows are equilibrated like
`NonNeg` rows (§5.3). Each factor is rounded to a power of two, so scaling and unscaling
change only exponents and are exact (§3.7). The scaling is skipped when the analysis finds the data
already equilibrated.

Scaled and original quantities have different types (§15.1), so a residual of the working problem
cannot be compared with a tolerance of the original one by accident.

### 6.5 The transformation stack

There are two spaces, `data Space = Original | Working`. A user's problem is a
`Problem 'Original`; in §5.1, §11.4, §13.2 and elsewhere, `Problem` without an index means that.
`mkProblem`, the constructors of §5.1 and `enter`, which copies an original problem into the working
space with the identity as its inverse, live in `Nesterov.Problem.Original`, the module rule 2 of
§2.6 keeps from the solvers; `Nesterov.Problem` defines the indexed type, and solvers take only
`Problem 'Working`. Presolve, dualization and scaling each implement:

```haskell
forward  :: Problem 'Working -> (Problem 'Working, Inverse)
backward :: Inverse -> Claim 'Working -> Claim 'Working             -- points and certificates
leave    :: [Inverse] -> Claim 'Working -> Claim 'Original          -- every backward, then enter's
```

The stack is a runtime list `[Inverse]`, whose length depends on what the analysis chose, so every
step stays in `'Working` and a composition of any length has one type. The index still does its
work at the two ends: only `enter` makes a working problem from an original one, only `leave` makes
an original claim, and `verify` takes only `Claim 'Original` (§6.6). `leave` takes the list and runs
every `backward` in it itself. A `leave` of the claim alone would let a front end that forgot a
`backward` type-check, since every step has the same type.

A `Claim` is a primal–dual point or a certificate, and for a point optionally a second, polished
candidate (§8.1). `backward` must map all of them, including the dual
values of removed rows and the reduced costs of removed columns. A property test requires that
`backward` of an exact solution of the transformed problem is an exact solution of the original
(§16.2).

### 6.6 One termination definition, one verifier

All solvers answer to the same tests, evaluated in the original space:

```
‖r_p‖∞ ≤ ε_abs + ε_rel · max(‖Ax‖∞, ‖s‖∞, ‖b‖∞)
‖r_d‖∞ ≤ ε_abs + ε_rel · max(‖Px‖∞, ‖Aᵀz‖∞, ‖q‖∞)
|gap|  ≤ ε_abs + ε_rel · max(|½xᵀPx + qᵀx|, |½xᵀPx + bᵀz|)
dist(s, K) ≤ ε_abs + ε_rel·‖s‖∞        dist(z, K*) ≤ ε_abs + ε_rel·‖z‖∞
```

and a point is `Solved` only if, in addition, the problem's `convex` field (§5.1, D30) says `P` is
positive semidefinite. These tests alone do not imply it: on `minimize −½x² + x` subject to `x ≥ 0`,
the point `(x, s, z) = (0, 0, 1)` passes all of them exactly, and the infimum is `−∞`. A point that
passes them with a nonconvex `P` is `Stopped NotConvex`, with the point as its `BestIterate`, and
one whose `P` is `Unproved` (§5.1) is `Stopped ConvexityUnproved`.

Certificates are tested relative to the magnitudes of the terms they cancel, entry by entry and
block by block, with `ε_inf` the preset's `ε`. A primal infeasibility certificate `z` must satisfy

```
|(Aᵀz)ⱼ| ≤ ε_inf · (|A|ᵀ|z|)ⱼ   for every column j
dist(z_b, K_b*) ≤ ε_inf · ‖z_b‖∞   for every cone block b
−bᵀz > ε_inf · |b|ᵀ|z|
```

and a dual infeasibility certificate `x` must satisfy

```
|(Px)ᵢ| ≤ ε_inf · (|P||x|)ᵢ   for every row i
dist((−Ax)_b, K_b) ≤ ε_inf · ‖(|A||x|)_b‖∞   for every cone block b
−qᵀx > ε_inf · |q|ᵀ|x|
```

where `|·|` is taken entrywise. `Zero` and `NonNeg` blocks, whose rows scaling may scale one by one
(§6.4), are tested row by row, each row as a block of one, and so are the rows of `v` in a `Box`
block; a block-wide `‖·‖∞` would let a large row hide a violation in a small one, and rescaling
the large row would change the verdict.

A scalar row has no scale of its own to measure a sign error against: for a `NonNeg` row,
`dist(zᵢ, ℝ₊) = |zᵢ|` when `zᵢ < 0`, so the second test would demand `zᵢ ≥ 0` exactly, and a
multiplier that should be `0` but is rebuilt by `backward` (§6.2, §6.3) as a sum of terms of size
`1` is off by rounding in either direction. So the verifier first projects the certificate's
`NonNeg` rows, and the `v` rows of `Box` blocks that have an infinite side, onto `K*`, clamping
each row, and then applies the tests to the projected certificate, which is the one it reports. The
rounding error moves into `Aᵀz` and `bᵀz`, where `(|A|ᵀ|z|)ⱼ` and `|b|ᵀ|z|` measure it without
depending on the row's scale. A dual certificate has nothing to clamp: its vector is `x`, and
`(−Ax)ᵢ` is computed from `x`, so clamping `(−Ax)ᵢ` would change nothing that the other tests see.
Its sign errors are handled by the snapping below, which changes `x`.

The entry tests measure a residual against the terms that cancel in it, so where nothing cancels
they demand an exact zero. A column `j` of `A` with one nonzero, or with terms of one sign, has
`|(Aᵀz)ⱼ| = (|A|ᵀ|z|)ⱼ`, and the test passes only if `(Aᵀz)ⱼ = 0` in `Double`. An exact
certificate has zeros there, but an interior-point method's has small positive multipliers in
`int K*`, of the size of `τ`, and clamping does not move a point already in `K*`. On `x₁ = 1`,
`x₁ = 2`, `x₂ ≥ 0`, the multiplier of `x₂ ≥ 0` is positive at every iterate, column `x₂` has only
that row, and the certificate would fail at every `τ > 0`. The dual tests have the same gap: on
`min ½x₁² − x₂` subject to `x ≥ 0`, every iterate has `x₁ > 0`, and row 1 of `P` has
`|(Px)₁| = (|P||x|)₁`. So, after clamping, the verifier **snaps** such entries to zero and then
tests:

- **Primal certificate.** For each column `j` that fails the first test, every `zᵢ` with
  `Aᵢⱼ ≠ 0` and `|bᵢzᵢ| ≤ ε_inf · |bᵀz|` is set to `0`. Such an entry adds almost nothing to the
  separation `bᵀz`, which is what the certificate proves; a row with `bᵢ = 0`, such as a bound
  `x₂ ≥ 0`, always qualifies. Two kinds of block need more than that:
  - A row `i` of a `Box` block's `v` adds to the separation through the block's `t` row as well,
    since the `t` row's inequality (below) ties `z_t` to `uᵢz⁻_{v,i} − lᵢz⁺_{v,i}`. Its share is
    `|bᵢzᵢ + ρᵢ|` with `ρᵢ = uᵢz⁻_{v,i} − lᵢz⁺_{v,i}` (`b_t = 1`, §5.3), which scaling row `i`
    leaves unchanged, and when it qualifies, `z_{v,i}` is set to `0` and `ρᵢ` is subtracted from
    `z_t`. As in `completeDual` and the `t`-row test below, `ρᵢ` sums only the finite sides: the
    `uᵢ` term is left out when `uᵢ = +∞` and the `lᵢ` term when `lᵢ = −∞`, never evaluated as
    `∞ · 0`, which is `NaN` in `Double`. The clamping above has already made `z⁻_{v,i} = 0` on a row
    with `uᵢ = +∞`, so leaving the term out changes no finite value. Zeroing `z_{v,i}` alone would
    leave `z_t` below what the `t` row requires: on `x₁ = −1` with the bounds `x₁ ≥ 0` and `x₂ ≥ 10`
    as one `Box` block, every iterate has `z_{v,2} = τ > 0`, which column `x₂` fails, and
    `z_t = −10τ`; with `z_{v,2} = 0` and that `z_t`, the `t`-row test reads `10τ ≤ ε_inf·10τ` and
    fails at every `τ`.
  - A block `b` of a non-scalar cone (`SecondOrder`, `Exponential`, `Power`, `GenPower`, `Psd`)
    that a failing column touches is set to `z_b = 0` as a whole when
    `Σ_{i∈b} |bᵢzᵢ| ≤ ε_inf · |bᵀz|`, a share that scaling leaves unchanged because §6.4 gives the
    block a single factor. Zeroing only the entries in the column's rows can move the block out of
    `K_b*` by a fraction of its size: on `(x₁, 1, −1) ∈ K_exp` and `(x₂, 1, 2) ∈ K_exp`, the second
    block's multiplier tends to `(−τ, (log 2 − 1)τ, τ/2)`, and zeroing its first entry leaves
    `(0, −0.307τ, 0.5τ)`, at relative distance `0.61` from `K_exp*` for every `τ`. A block that
    carries more than that share of the separation is snapped entry by entry, as a scalar row is.

  Snapping then runs on each block that fails its own test, whether or not any column, in the block
  or elsewhere, failed the first: a non-scalar block that fails its cone test, and a `Box` block that
  fails its `t`-row test. The blocks are tested after the columns have been snapped, on the values
  that leaves, because a large row of a `Box` block can hide a rounding error in a small one until it
  is zeroed. On `x₁ + x₂ = 1`, `x₁ + x₂ = 2` with `x₂ ∈ [0, 1]` and `x₃ ≥ 5` in one `Box` block,
  `z_{v,2} = −5·10⁻¹⁷`, `z_{v,3} = 10⁻⁹` and `z_t = −5·10⁻⁹` pass the `t`-row test, `5·10⁻¹⁷`
  against `10⁻¹⁶`. Column `x₃` fails, and snapping it leaves `z_{v,3} = z_t = 0`, where the test
  reads `5·10⁻¹⁷` against `5·10⁻²⁵`. The block then fails and `z_{v,2}` is snapped too.
  Rounding in `backward` (§6.2, §6.3) or in conic splitting (§8.2) leaves such a block, when it
  should be zero, at a size the column test cannot see and the block test cannot forgive: on
  `x₁ + x₂ = 1`, `x₁ + x₂ = 2` and `(1, x₂) ∈ SecondOrder 2`, a multiplier `z_b = (0, −10⁻¹⁶)` gives
  `|(Aᵀz)₂| ≤ 10⁻¹⁶`, within `ε_inf · (|A|ᵀ|z|)₂ = 2·10⁻⁸`, and `dist(z_b, K_b*) = 7·10⁻¹⁷`,
  against `ε_inf · ‖z_b‖∞ = 10⁻²⁴`; a finite `Box` row `x₂ ∈ [0, 1]` fails its `t`-row test the
  same way. The failing block is treated as a failing column's block is: a non-scalar block is
  zeroed whole when its share qualifies and otherwise entry by entry; in a `Box` block each `v` row
  whose share qualifies is zeroed, and `z_t` is then replaced by `completeDual`'s value (§5.3) for
  the snapped `z_v` when that moves `z_t` by no more than `ε_inf · |bᵀz|`, since `z_t` has no
  column and the `t`-row test is the only one it enters.
- **Dual certificate.** For each row `i` that fails the `P` test or its scalar-row cone test, and
  for each block `b` of a non-scalar cone that fails its cone test, every `xⱼ` with `Pᵢⱼ ≠ 0` or
  `Aᵢⱼ ≠ 0` (for a block, `A_{b,j} ≠ 0`) and `|qⱼxⱼ| ≤ ε_inf · |qᵀx|` is set to `0`. That also
  covers a variable's bound row whose entry postsolve leaves at `xⱼ = −10⁻¹⁶`. The blocks are
  needed: on `min −x₂` subject to `‖x₁ − 2‖₂ ≤ 1` (a `SecondOrder 2` block) and `x₂ ≥ 0`, every
  iterate has `x₁` between `τ` and `3τ`, so `(−Ax)_b = (0, x₁)` is at distance `x₁/√2` from the
  cone, against a scale of `x₁`, while no `P` row or scalar row fails on `x₁`.

Snapping is one pass, over the failing columns and then the blocks that fail after them, or over the
failing rows and blocks, so it is deterministic and costs one sweep of `A` and `P`. Every share in
the pass is compared with `|bᵀz|` or `|qᵀx|` as it stood before the pass, after clamping: the
threshold is frozen, so the order in which entries are zeroed cannot change which ones qualify. The
snapped certificate is renormalized to `bᵀz = −1` or `qᵀx = −1`, since snapping and clamping both
change the separation; if the snapped `bᵀz` or `qᵀx` is not negative (many small shares can add up
to the whole separation), there is nothing to renormalize and the certificate fails. Otherwise every
test above is then applied to it, unchanged, including the cone tests of the blocks whose entries it
zeroed (zeroing one entry of a `SecondOrder` or `Exponential` block can leave `K*`, and the block
test reports it). So snapping never accepts a vector that would fail the tests: it only chooses
which vector to test, and the reported certificate is the snapped one. It keeps the tests'
invariance: scaling row `i` by `eᵢ` leaves `bᵢzᵢ` unchanged, scaling column `j` leaves `qⱼxⱼ`
unchanged, and scaling `b` or `q` scales both sides of its criterion.

A `Box` block of a primal certificate is not tested by its `v` rows alone. When both sides of a
row are finite, that row of `(Box l u)*` allows `z_{v,i}` of either sign, and the block's whole
constraint is the `t` row's inequality of §5.3. Without that inequality, `z = (z_t, z_v) = (−1, 0)`
would have `Aᵀz = 0` and `bᵀz = −1`, and would "prove" every finite box infeasible. The verifier
does not trust a `z_t` from a solver, since conic splitting (§8.2) keeps its own, and it tests

```
max(0, Σ_{uᵢ<∞} uᵢ z⁻_{v,i} − Σ_{lᵢ>−∞} lᵢ z⁺_{v,i} − z_t)
    ≤ ε_inf · (|z_t| + Σ_{uᵢ<∞} |uᵢ| z⁻_{v,i} + Σ_{lᵢ>−∞} |lᵢ| z⁺_{v,i})
```

in the units of `bᵀz`. Scaling row `i` of `v` by `eᵢ` multiplies `lᵢ` and `uᵢ` by `eᵢ` and
`z_{v,i}` by `eᵢ⁻¹`, so both sides of this test are unchanged, which `‖z_b‖∞` would not be. In
a dual certificate, `(−Ax)_t = 0`, and `Box l u` at `t = 0` is a sign condition on each row of `v`
(`≤ 0` where `uᵢ < ∞`, `≥ 0` where `lᵢ > −∞`), so it is tested row by row with no coupling.

A certificate is reported normalized, `bᵀz = −1` or `qᵀx = −1`. Absolute
thresholds after that normalization would not do: with `bᵀz = −1`, `Aᵀz` carries the units of
`A/b`, so scaling one column of `A` by `2⁴⁰` puts a rounding error of `10⁻⁴` into `Aᵀz` that no
`Double` vector avoids, and scaling `b` by `2⁻⁴⁰` inflates `dist(z, K*)` by `2⁴⁰`. The tests above
are unchanged by scaling rows (with their cone block), columns, `b`, `q` or `P` by positive
factors, so the metamorphic test of §16.2 can pass in floating point. Like MOSEK's and Primal's
(§3.6 item 3, §3.7 item 4), they measure a certificate against the data it combines. The first
test of each kind has a backward-error reading: there is a perturbation
of `A` (or `P`) by at most `ε_inf` relative in each entry for which `z` (or `x`) is exactly in the
null space, and the last says the separation `bᵀz < 0` is larger than the rounding in computing it.
The left sides are computed with compensated summation, so their own rounding is far below
`ε_inf` at every preset.

- **Tolerances are a preset, not five knobs** (§3.6 item 2): `High` (`ε = 10⁻⁸`, the default),
  `Medium` (`10⁻⁶`), `Low` (`10⁻⁴`), or `Custom`. Each preset has a **reduced** tier (for `High`,
  Clarabel's reduced values), used only for the second chance below.
- **The verifier decides.** A solver stops on its own cheap, scaled test and returns a claim. The
  claim is mapped back (§6.5) and measured. If it passes, the outcome is `Solved Full`. If it fails
  only because of unscaling, the solver is resumed with its internal tolerance tightened by the
  observed ratio, a bounded number of times. This closes the gap of §3.6 item 7.
- **The second chance.** When a solver stops without passing (a stall, a limit, a numerical
  failure), its best iterate is measured against the reduced tier. Passing gives `Solved Reduced`;
  failing gives `Stopped` with the measures. An outcome never says more than was measured.
- The verifier measures the claim as it will be published: the original-space point or certificate
  after every inverse of §6.5, not a solver's internal state. `verify :: Preset -> MemoryBudget ->
  Problem 'Original -> Claim 'Original -> Outcome` (the budget is for §5.1's convexity test) then
  builds the `Outcome` from exactly the values it measured, so a value that is right inside and
  wrong in the report is caught (§3.7), and no `Outcome` exists before a measurement (§15.2). The
  front end returns the `Report` beside the outcome, in a `Result` (§5.4), because the report is not
  evidence.
- For the tests above, the verifier shares no code with the solvers beyond the matrix–vector product
  and the cone distance (§2.6 rule 4), and it is the most heavily tested module in the library. The
  convexity test (§5.1) also shares the ordering and the LDLᵀ of §4.2 and §4.3 with them, so an
  error there could reach both; its verdicts are therefore checked against exact rational
  arithmetic (PLAN M2.4).

### 6.7 Set-backs and fallback

Every solver counts **set-backs**, generalizing §3.6 item 13: a regularized pivot, a refinement that
did not reach its tolerance, a step length below a threshold, a non-finite value caught at a
kernel's exit, an iterate leaving the cone, a residual that rose. Each has a local remedy tried
first (§7.5). Past a limit, the solver stops with its best iterate and the front end moves to the
plan's next entry (§11.3), warm-started where the next solver can use the point. The report records
every set-back and every fallback. A user sees one `Outcome`; a developer sees why.

---

## 7. Interior-point solver

The default solver for the conic form. Primary references: [Clarabel] for the whole, [CVXOPT] and
[ART03] for the symmetric cones, [DA22] and [ChenGoulart] for the nonsymmetric ones, [Mehrotra92]
and [WrightPD] for the predictor–corrector.

### 7.1 The homogeneous embedding

Find `(x, z, s, τ, κ)` with

```
P x + Aᵀz + q τ = 0
A x + s − b τ   = 0
−(xᵀP x)/τ − qᵀx − bᵀz = κ
(s, z) ∈ K × K*,   τ, κ ≥ 0,   sᵀz = 0,   τκ = 0
```

If `τ > 0`, `(x, s, z)/τ` solves (P) and (D). If `κ > 0`, then `bᵀz < 0` gives a primal
infeasibility certificate or `qᵀx < 0` a dual one. This is the embedding of [AY99] and [SCS21]
specialized to (P) as in [Clarabel]; for `P = 0` it is the model of §3.6 item 1.

### 7.2 Scalings and the step

- **Symmetric cones:** the Nesterov–Todd scaling `W` with `Wᵀ⁻¹s = Wz = λ` [NT97, NT98], computed
  as in [CVXOPT]: diagonal for `NonNeg`, a hyperbolic Householder form for `SecondOrder`, and for
  `Psd` from two Cholesky factors and one SVD.
- **Nonsymmetric cones:** the dual scaling `H = μ ∇²f*(z)` as the baseline, and the primal–dual
  scaling of [DA22] (a quasi-Newton update of the dual scaling that satisfies both secant
  equations) as the default once implemented, because it is what makes the higher-order corrector
  effective.
- **Predictor–corrector** [Mehrotra92]: an affine step, the centering parameter `σ = (1 − α_aff)³`,
  then a combined step with the second-order correction (for nonsymmetric cones, the third-order
  correction of [DA22]). The two steps share one factorization.
- **Step length:** the largest step keeping `(s, z, τ, κ)` in the cone, times 0.99. With
  nonsymmetric cones a backtracking search additionally keeps the iterate in a neighbourhood of the
  central path.
- **Initial point:** for symmetric cones, the least-squares point of [CVXOPT], shifted into the
  cone; with nonsymmetric cones present, the central point of each cone and `τ = κ = 1`.
- **`Box` cones** are handled as two nonnegative blocks, `v − τ·l ≥ 0` and `τ·u − v ≥ 0`, sharing a
  row of `A` without doubling it. This is exact because the block's `t` row is the constant row, so
  `t = τ` (§5.3).

### 7.3 The linear system

Each iteration solves, for two right-hand sides,

```
[ P + εI      Aᵀ    ] [Δx]   [r₁]
[   A     −(H + εI) ] [Δz] = [r₂]            H = WᵀW  (block diagonal by cone)
```

and recovers `Δτ`, `Δs`, `Δκ` by back-substitution. The matrix is quasidefinite, so §4.3 applies:
one ordering for the whole solve, signs known in advance.

- **Static regularization** `ε` makes the matrix quasidefinite when `P` is singular or `A` is
  rank-deficient. **Dynamic regularization** replaces a bad pivot. **Iterative refinement** then
  solves the *unregularized* system to a relative tolerance, so regularization costs iterations of
  refinement, not accuracy. Starting magnitudes are Clarabel's published defaults (§3.1).
- **Second-order cones** keep the matrix sparse: `H` for a cone of dimension `k` is diagonal plus
  rank two, and is expanded with two extra rows and columns instead of a dense `k×k` block [ECOS].
- **Dense columns** of `A` are split off and handled by a Schur complement [KDA96].
- **Normal equations**, when `P = 0` and the symbolic analysis says they are cheaper (§3.4).
  Eliminating `Δz` from the rows of `NonNeg` (and `Box`) cones, whose `H` is diagonal, gives
  `Aₙᵀ H⁻¹ Aₙ`, an `n × n` block on `Δx`; the rows of `Zero` cones, whose `H` is zero, stay in a
  smaller quasidefinite system `[[Aₙᵀ H⁻¹ Aₙ + εI, A₀ᵀ], [A₀, −εI]]`. `Aₙᵀ H⁻¹ Aₙ` is a positive
  diagonal `D` when two conditions hold. First, every row of a `NonNeg` or `Box` block, other than
  a `Box` block's constant `t` row, must be a bound row (§5.1). This is a condition on `Box` rows as
  much as on `NonNeg` rows: `qp`'s `l ≤ Ax ≤ u` has no `NonNeg` rows and still gives a full
  `Aₙᵀ H⁻¹ Aₙ`. Second, every variable must have at least one finite bound, so there is no free
  variable, which would leave a zero in `D` and `ε⁻¹` in `D⁻¹`. An infinite `Box` side adds nothing
  to `D`, and the `t` row has no entries in `A`, so neither counts as a bound. LPs from `lp` and the
  MPS reader, whose bounds are all `Box` rows, qualify. Eliminating `Δx` as well then gives the
  classical LP normal equations `A₀ D⁻¹ A₀ᵀ` of size `m₀ × m₀`.
  The analysis compares the three systems; an LP with equality rows, the common case, is not
  excluded.
- **Semidefinite cones** contribute dense blocks. A sparse aggregate pattern is decomposed
  chordally into smaller cones with equality constraints between overlaps, with clique merging
  [VA15, COSMO], and the dual is completed afterwards.

### 7.4 Termination inside the solver

On the scaled problem, the tests of §6.6 for `(x, s, z)/τ`, and the certificate tests, with §6.6's
clamping and snapping, for the unnormalized iterate when `κ/τ` is large. These are a cheap proxy;
the verifier decides (§6.6).

### 7.5 Local remedies

Tried in order before a set-back is escalated (§6.7): refine again against a refactorization with
larger static regularization; shorten the step (0.99 → 0.9 → 0.5); recentre with a pure centering
step; restart the scaling from the dual scaling (nonsymmetric cones); restart from the current point
re-centred. Each remedy is recorded.

---

## 8. First-order and splitting solvers

Chosen for low accuracy, parametric sequences, and problems too large to factor (§11.3). They
converge linearly at best, so `High` accuracy from them is reached through polishing or not at all.

### 8.1 ADMM for quadratic programs

OSQP's algorithm [OSQP] for problems whose cones are `Zero`, `NonNeg` and `Box`. Per iteration: one
solve with the matrix `[[P + σI, Aᵀ], [A, −ρ⁻¹I]]`, a projection onto the box (clamping to `[l, u]`,
since `t = 1`, §5.3), and a dual update.

- The matrix is constant, so it is factored once. `ρ` is a vector, larger on equality rows, and is
  adapted from the ratio of the scaled residuals; a change refactors numerically (in place, §4.3).
- **Indirect variant:** conjugate gradients on `P + σI + ρAᵀA`, warm-started, when the
  factorization does not fit.
- **Infeasibility** from the differences of successive iterates [Banjac19], normalized as in §6.6.
- **The `t` rows of `Box` blocks** are stripped internally, since they have a zero primal residual
  and ADMM would leave their multipliers at zero; `(s_t, z_t)` is restored on every claim and
  certificate by `completeDual` (§5.3).
- **Polishing:** guess the active constraints from the dual signs, and solve the
  equality-constrained QP on them with refinement. The solver does not judge the result, because it
  cannot see the original space (§2.6 rule 2). Its `Claim` carries both the ADMM iterate and the
  polished point; after `backward` (§6.5), the front end has the verifier measure both and publishes
  the polished point only if it passes at a tier at least as high as the iterate's, with no larger
  residuals.
- **Warm start and parametric solves:** `q`, `b`, `l`, `u` change without refactoring; a value
  change in `P` or `A` refactors numerically only.

### 8.2 Splitting for cone programs

SCS 3's algorithm [SCS21]: Douglas–Rachford splitting on the homogeneous embedding of (P) as a
linear complementarity problem. Per iteration: one solve with `[[P + ρ_x I, Aᵀ], [A, −ρ_y⁻¹I]]`
(factored once, or conjugate gradients), and one projection onto `K` (§5.3). It supports every cone,
returns certificates through the embedding, and is accelerated by Anderson acceleration with the
safeguards of [AA20]. The dual scale is adapted as in §8.1. This is the solver for large
semidefinite problems at `Low` accuracy and the universal fallback: it needs only projections and
products, so it runs when everything else has failed.

### 8.3 Primal–dual hybrid gradient

For linear programs (and, as an extension, QPs) too large to factor: matrix-free, with products by
`A` and `Aᵀ` only. The base iteration is [ChambollePock]; what makes it practical is the set of
enhancements in PDLP [PDLP, PDLP25]: diagonal preconditioning, adaptive step sizes, a primal weight
balancing the two residuals, adaptive restarts, and infeasibility detection from the iterates. The
restarted Halpern variant with reflection [cuPDLPx] replaces the averaging scheme. Feasibility
polishing gives a feasible point early when optimality at `Low` accuracy is enough. As in ADMM, the
`t` rows of `Box` blocks are stripped, and `z_t` is restored by `completeDual` (§5.3).

It is implemented last among the three and is never a default on problems that can be factored
(§3.4).

---

## 9. Smooth solvers and line search

For the oracle form (§5.2).

### 9.1 Line searches

| Search | Guarantees | Used by |
| :--- | :--- | :--- |
| Backtracking (Armijo) [NW ch. 3] | sufficient decrease | Newton, proximal gradient |
| Moré–Thuente [MoreThuente] | strong Wolfe, by safeguarded cubic interpolation | L-BFGS, nonlinear CG |
| Hager–Zhang [HagerZhang] | approximate Wolfe, accurate near the minimizer | L-BFGS at tight tolerances |
| Exact, for quadratics | closed form | CG, quadratic models |

A line search is a state machine too: it asks for one evaluation at a time and returns a step or a
reason (`StepTooSmall`, `NotADescentDirection`, `MaxEvaluations`), which is a set-back (§6.7).

### 9.2 Methods

| Method | For | Source |
| :--- | :--- | :--- |
| Gradient descent, with Nesterov acceleration and adaptive restart | a baseline, and cheap gradients | [Nesterov83, Restart] |
| Nonlinear conjugate gradients | large `n`, no memory for pairs | [HagerZhang] |
| L-BFGS (two-loop recursion) | the default without a Hessian | [LBFGS] |
| L-BFGS-B | box constraints | [LBFGSB] |
| Newton with a modified Cholesky factorization | explicit Hessians, small or sparse | [NW ch. 3], [BV ch. 9] |
| Newton–CG (truncated) | Hessian–vector products only | [NW ch. 7] |
| Newton with equality constraints, after a least-squares feasibility phase | `Ax = b`, `f` known convex | [BV ch. 10] |
| Trust region: Steihaug–CG, and Moré–Sorensen when dense | nonconvex `f`; the default with a Hessian when `f` is not known convex (§14.6) | [Steihaug83, MoreSorensen83, ConnGouldToint] |
| Trust region with bounds | nonconvex `f` with a box | [ConnGouldToint] |

Newton with equality constraints has no problem form of its own: `Smooth` and `Composite` (§5.2)
have no rows, and release 0.1 has no verifier for rows' KKT conditions. It is an internal component
of `Nesterov.Solver.Smooth`, used by the local NLP solvers of §14.6 for steps on linear equality
rows, and becomes reachable by users through `minimizeLocal` on a `Nonlinear` whose rows are linear
equalities, whose variables have no finite bounds, since the method ignores bounds, and whose `f`
is known convex, when M16.2 adds the row KKT tests. An oracle's linearity and convexity cannot be
checked (§5.2), so the `Nonlinear` declares them: its `structure` field (§14.2) states that the
rows are linear, with `A` and `b`, and that `f` is convex, and it must have a `hessian`. Without
that declaration `minimizeLocal` never chooses this method. Any other such `Nonlinear` goes to the
local
solvers of §14.6. It factors its KKT system with `nesterov-linalg`'s quasidefinite LDLᵀ (§4.3), not
through the linear-solve solver of §10.2, which rule 3 of §2.6 keeps it from importing. The method
factors in the inertia mode of §4.3 (D24), which requires `(n, m, 0)`; an oracle that claims
convexity wrongly therefore gives a reported failure, never a step along a direction that is not
one of descent.

The method has two phases. The first always runs: from the start point `x₀`, it computes the
least-squares point `x₀ + Δx` of `min ½‖Ax − b‖²` nearest `x₀`, from the regularized system

```
[[δI, Aᵀ], [A, −I]] [Δx; −r] = [0; b − Ax₀]
```

with iterative refinement toward `δ = 0`, one factorization with the block order and sparsity of
the KKT matrix `[[∇²f, Aᵀ], [A, 0]]`. Here `r = b − A(x₀ + Δx)`, `(AᵀA + δI)Δx = Aᵀ(b − Ax₀)`, and
the refinement converges to `Δx = A⁺(b − Ax₀)` even when `A` is rank-deficient and `Ax = b` is
inconsistent. The matrix has inertia `(n, m, 0)` for every `A`, so the check of §4.3 applies to it
as to the Newton steps. The other orders do not serve: `[[I, A], [Aᵀ, −δI]] [r; x] = [b; 0]` also
gives the least-squares point but has inertia `(m, n, 0)`, and `[[I, Aᵀ], [A, −δI]] [x; y] = [0; b]`
has the right inertia but finds the minimum-norm solution of `Ax = b`, whose `y` grows as `1/δ`
when `Ax = b` is inconsistent, so its refinement diverges. Projecting `x₀` rather than `0` keeps a
start that is already feasible: a log barrier or an analytic centre has `dom f` away from `0`, and
`A⁺b` can lie outside it. If `f` is `OutOfDomain` at the least-squares point, the method stops
there with `Stopped` and the point as its `BestIterate`; it does not fall back to the
infeasible-start method, whose stall it exists to avoid. If the violation `‖Ax − b‖`
there is above the tolerance, `Ax = b` is inconsistent, and the result is `LocallyInfeasible` at
that point, where the gradient `Aᵀ(Ax − b)` of the violation is zero to rounding by construction;
`LocalOutcome` has no certificate constructor, and for linear rows that point is the evidence a
certificate would carry. Otherwise the second phase is Newton's method from that feasible point
[BV ch. 10], with backtracking on `f` alone. Starting feasible avoids the infeasible-start method's
stall on a rank-deficient, inconsistent `A`, where the regularized step leaves the residual
unchanged.

### 9.3 Termination

Gradient norm relative to its initial value and to `1 + |f|`; for constrained variants the norm of
the projected gradient or of the KKT residual. A stop on a small step or a small decrease is
reported as `Stalled`, not as success.

### 9.4 Proximal methods

Proximal gradient and FISTA [FISTA] with backtracking and adaptive restart [Restart], for
`f + g` with `g` from a library of proximal operators [Parikh14]: `ℓ₁`, `ℓ₂`, `ℓ∞`, the elastic net,
indicator functions of boxes, simplices, balls and each cone of §5.3, and their compositions with
scaling and translation. The cone projections are §5.3's.

---

## 10. Specialized solvers

Each solves one structure much faster than a general method. The front end selects them by
recognizing the structure (§11.1); none is needed for correctness.

| # | Solver | Structure | Method |
| :--- | :--- | :--- | :--- |
| 10.1 | Dual active set | Small dense strictly convex QP, especially warm-started sequences | [GoldfarbIdnani], with [DAQP]'s recursive LDLᵀ updates |
| 10.2 | Linear solve | Unconstrained or equality-constrained QP | One LDLᵀ of the KKT matrix (§4.3), refined |
| 10.3 | Least squares | `min ‖Ax − b‖₂`, optionally with equalities or Tikhonov term | Sparse: normal equations, or the augmented system `[[I, A], [Aᵀ, −δI]]` through the quasidefinite LDLᵀ of §4.3 with refinement, which keeps `κ(A)` rather than its square; dense: Householder QR (§4.4); LSMR when matrix-free. There is no sparse QR (§21.7) |
| 10.4 | Structured regression | Nonnegative least squares; lasso and elastic net | [LawsonHanson]; coordinate descent with screening [Glmnet] |
| 10.5 | Dual revised simplex | LP needing a basic solution or a warm start from a basis | [HiGHS, Maros]: sparse LU with updates, dual steepest edge, bound flipping |
| 10.6 | Crossover | An interior LP solution to a basic one | [AY96] |
| 10.7 | Scalar and projection problems | One-dimensional minimization; projection onto a simplex or ball | Brent's method; sorting-based projections |
| 10.8 | Network simplex | LP whose constraint matrix is a node–arc incidence matrix (min-cost flow, transportation, assignment) | Spanning-tree bases with strongly feasible pivots [AhujaMagnantiOrlin] |

The simplex (10.5) is the largest item in the library after the interior-point method and is
scheduled late (§18). It is in scope because basic solutions, exact warm starts and the
reoptimization that mixed-integer programming needs (§13) all depend on it. It takes `Box` rows as
bounded rows or, through `variableBounds`, bounded variables, so it has no `t` row; its claims get
`z_t` from `completeDual` (§5.3), and so do the network simplex's (10.8).

The network simplex (10.8) was added on 2026-12-09 (D26). Network structure is common in models that
users write, and on it a basis is a spanning tree, so a pivot costs a tree update, not an LU update.
Recognition is exact. Bound rows are first separated into variable bounds by §5.1's
`variableBounds`, since in (P) they are rows of `A`; then every remaining column must have at most
two nonzeros, `+1` and `−1`, after a choice of row signs, which is a two-colouring of the rows and
so rules out the bidirected odd cycles that give half-integral vertices. Its basic solutions are
integral when `b` and every finite arc bound are integral. Recognition runs on the original
problem, when the plan is made, so the transformations of §6.2–§6.4 are restricted when it is
chosen, as §11.3 says, to keep the structure it recognized. §13 could use that to skip branching on
network problems with integral data; it is not planned.

---

## 11. The front end

### 11.1 Classification

From the analysis (§6.1) and the cones:

- the **class**: LP, QP, SOCP, SDP, exponential/power, mixed, in the lattice of §11.2;
- **structure**: no constraints; equalities only; bounds only; strictly convex `P`; least-squares
  and lasso form, read from the `Problem`'s `structure` field (§5.1), which the modelling language
  (§12.6) and `lsq` fill, never guessed from `P`; network structure (§10.8);
- **size**: `n`, `m`, nonzeros, and from the symbolic analysis the predicted `nnz(L)` and flops;
- the **request**: accuracy preset, whether duals, certificates or a basic solution are required,
  a warm start if given, a time limit, a memory budget.

### 11.2 Capabilities

Each solver declares what it can do, as data, in the manner of CVXPY's solver table (§3.5):

| Solver | LP | QP | SOC | PSD | Exp/Pow | Certificates | Warm start | High accuracy | Matrix-free |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| Interior point (§7) | ● | ● | ● | ● | ● | ● | — | ● | — |
| ADMM (§8.1) | ● | ● | — | — | — | ● | ● | by polishing | ● |
| Conic splitting (§8.2) | ● | ● | ● | ● | ● | ● | ● | — | ● |
| PDHG (§8.3) | ● | ○ | — | — | — | ● | ● | — | ● |
| Dual simplex (§10.5) | ● | — | — | — | — | ● | ● (basis) | ● | — |
| Active set (§10.1) | ● | ● | — | — | — | ● | ● | ● | — |
| Network simplex (§10.8) | network only | — | — | — | — | ● | ● (tree) | ● | — |
| Linear solve (§10.2) | equality-only | equality-only | — | — | — | ● | ● | ● | — |
| Least squares (§10.3) | — | least squares, with equalities | — | — | — | ● | — | ● | ● (LSMR) |
| Structured regression (§10.4) | — | NNLS, lasso, elastic net | — | — | — | — | ● (path) | ● | — |

A test asserts that each solver solves a small instance of every class it claims (§16.4).

### 11.3 Selection

`plan :: Request -> Classified -> Plan` is a pure, total function. A `Plan` is an ordered list of
(solver, settings) with the **reason** for each, so `explain` can print why. Integer, SOS,
semi-continuous or disjunctive structure selects branch and cut before any rule below, and the rules
then choose its node solver (§13.6). Rules, first match first:

| # | If | Then | Because |
| :--- | :--- | :--- | :--- |
| 1 | The user named a solver | that solver, no fallback unless asked | The user knows something the classifier does not |
| 2 | Unconstrained or equality-only QP, unless rule 3 takes it | linear solve (10.2) | It is one factorization |
| 3 | Least-squares structure with `c = 0` and only `Zero` rows; or with `c = 0` and, as its only rows, `x ≥ 0` on every variable; or least-squares structure with a lasso term and `c = 0`, or with an elastic-net term whose `λ₂ > 0` covers every variable with `cⱼ ≠ 0`, with no rows beyond its epigraph; network LP | 10.3; 10.4 (NNLS); 10.4 (lasso); 10.8 | Each is the class its solver takes (§11.2), and no wider |
| 4 | LP with a basis to warm-start from, or a basic solution required | dual simplex; or IPM then crossover if cold | §3.4 |
| 5 | Small dense QP (`n` below a threshold) with a warm start | active set (10.1) | Sequences such as MPC |
| 6 | A session (`withSession`), accuracy `Medium` or `Low` | ADMM, or splitting for cones | Factorization reuse and warm starts (§3.2) |
| 7 | Predicted factorization within the memory budget | **interior point** | The default (D3) |
| 8 | Otherwise, LP | PDHG | §8.3 |
| 9 | Otherwise | ADMM (QP) or splitting (cones), indirect | §8.2 |

A session is planned once, at `withSession`, before any solve or `update`: its workspace is
allocated and its matrix factored there, and it keeps that solver for its life, since an
interior-point workspace cannot become an ADMM one. So rule 6 asks only whether the request is a
session, which is what makes factorization reuse and warm starts pay. Only four solvers have a
session: the interior-point method, ADMM, splitting and the dual simplex (§11.4). So a session's
plan skips every rule whose solver has none: rules 2, 3, 5 and 8. A session at `High` falls through
to rule 7, and over the memory budget to rule 9, for an LP as well. Rule 1 with a solver that has no
session is `Refused`'s `SetupError`, returned by `withSession`.

Rule 3's guards are the constraint classes of §11.2. `structure` is filled whenever the objective
has the form, also for constrained least squares, constrained lasso or a portfolio model with a
lasso term, and those fall through to the general rules. The guards also require `c = 0` for 10.3,
NNLS and the pure lasso: they solve on `(D, y)`, and `½‖Dx − y‖₂² + cᵀx` with `c` outside the
range of `Dᵀ` can be unbounded, as can the lasso when `|cⱼ|` exceeds `λ` on a zero column of `D`,
which the general rules detect with a certificate and these solvers cannot (§11.2's certificate
column). An elastic-net term is strongly convex in the variables its `λ₂` covers, so its
objective is bounded whatever `c` is on them; a variable it does not cover, with `cⱼ ≠ 0`, can
still be unbounded, so the guard requires the cover. NNLS needs `x ≥ 0` on every variable: a free
column is outside its active-set method, and a problem with one falls through to the general
rules. Both the lasso and the elastic net solve on `(D, y)`, so they need the least-squares
structure beside the penalty. A
problem with `c ≠ 0` keeps `structure` for the rules that follow.

Rule 2 leaves out the problems rule 3 takes. Every problem 10.3 takes is unconstrained or has only
equalities, so without that exclusion rule 2 would catch them all and 10.3 would never run. An
equality-only least-squares problem with `c ≠ 0` fails rule 3's guard and so stays with rule 2's
linear solve, which detects unboundedness with a certificate. 10.3 solves on `D` and never forms
`DᵀD`, which squares the condition number.

The plan is made from the analysis (§6.1), before presolve runs. When it chooses 10.3 or 10.4,
which need `structure`, presolve runs only reductions that carry `structure` exactly (§5.1): fixed
columns, and row reductions that leave the objective alone. It skips any other column reduction,
such as eliminating a column singleton that is a column of `D` or a lasso epigraph column `tⱼ`. So
the chosen solver always receives the `structure` it was chosen for.

When it chooses the network simplex (10.8), the node–arc incidence matrix must survive the same way.
The dualizer (§6.3) is skipped: a minimum-cost flow problem with many more bounded arcs than nodes
is just what its cost comparison would dualize, and the dual's matrix is the incidence matrix's
transpose, not an incidence matrix. Scaling (§6.4) is skipped except for the objective factor `σ`:
row factors `e_u ≠ e_v` turn an arc's column `(+1, −1)` into `(+e_u d_j, −e_v d_j)`, a generalized
network with gains, which has no spanning-tree basis with `±1` pivots. Presolve runs only reductions
that keep every column's entries in `{0, ±1}` with at most one of each sign: fixed columns, bound
tightening, and removal of empty rows (isolated nodes). Recognition (§10.8) is repeated on the
working problem, and a failure there is a planner bug that a test fixes, not a fallback.

**Fallbacks** are appended to whatever was chosen: after the interior-point method, the same with
presolve off and stronger regularization, then conic splitting warm-started from its best iterate;
after a first-order method that stalled short of the requested accuracy on a problem that can be
factored, the interior-point method. `Stopped ConvexityUnproved` (§5.4) starts no fallback, since no
other solver changes what is known about `P`.

The thresholds (rule 5's size, the memory budget's default, the relative cost that tips rule 6) are
constants in one module, each with the benchmark that set it. Until M10 they are estimates, and the
plan step that tunes them says so (PLAN M10.4). Selection must never be clever silently: `Report`
always contains the plan.

### 11.4 The API

```haskell
solve     :: Settings -> Problem -> Result Outcome                  -- pure; iteration limits only
solveIO   :: Settings -> Hooks -> Problem -> IO (Result Outcome)    -- deadline, cancel, log
plan      :: Settings -> Problem -> Plan                            -- what solve would do, and why
minimize  :: SmoothSettings -> Composite -> Vector Double -> Result LocalOutcome

-- Sessions: factor once, solve many.
withSession   :: Settings -> Problem -> (forall s. Session s -> ST s a) -> Either SetupError a
withSessionIO :: Settings -> Problem -> (forall s. Session s -> IO a) -> IO (Either SetupError a)
update        :: Session s -> Update -> ST s (Either UpdateError ())  -- q, b, offset, bounds, P or weights, A
updateIO      :: Session s -> Update -> IO (Either UpdateError ())
maximizing    :: Update -> Update                    -- negates the P, q and offset it carries
resolve       :: Session s -> ST s (Result Outcome)
resolveIO     :: Session s -> Hooks -> IO (Result Outcome)              -- deadline, cancel, log
```

`withSessionIO` is for loops driven from outside, such as model predictive control: `updateIO` and
`resolveIO` are the `IO` forms of `update` and `resolve`, and `resolveIO` runs the `IO` driver with
`Hooks`. `stToIO` cannot lift `update` here, because it needs `s ~ RealWorld` and `s` is rigid in
the callback. The rank-2 `s` still keeps the handle from escaping. `update` changes values only,
never the pattern or the number of rows, so the preallocated workspace (§1.4) and the dimension tags
(§4.1) stay valid. An `update` that changes `P` runs the convexity test (§5.1) on the new `P` first,
and a nonconvex one is an `UpdateError` that changes nothing in the session. In a session whose
problem has `squares` (§5.1), an `Update` may carry new weights `wₖ` instead of `P`: the session
forms `P` from them and the terms it kept, a negative or non-finite weight is an `UpdateError`, and
no test runs. An `Update` that carries `P` itself drops `squares`.

**Updating a maximization.** An `Update` carries the stored values, which are negated when `sense =
Maximize` (§5.1). `maximizing` takes an `Update` written in the sense of the maximization and
negates `P`, `q` and `offset` where it carries them; `b`, `A` and the bounds are the same in either
sense and are left alone. So are the weights of `squares`, which are those of the stored `P` and
never negative. So after reading an `OBJSENSE MAX` file, new profits `c` are sent as `update session
(maximizing u)`, with `u` holding `q = c`. `update` does not negate by itself, so that the values
read from a `Problem` can be changed and sent back with the same sign. Nothing detects a forgotten
`maximizing`, because the result is a valid problem; the Haddock of `Update` says so.

**Presolve in a session.** The reductions of §6.2 are justified by values: a fixed variable, a
duplicate or dependent row, a tightened bound or a forcing row may stop being one after an `update`,
and its `Inverse` would then map the working solution to a wrong original one. The dualizer's split
also depends on values, since a bound that becomes infinite splits into nothing (§6.3). So a session
runs neither presolve nor the dualizer. Its stack holds only scaling (§6.4), and `update` maps the
changed values through its forward map with the factors kept fixed (they stay powers of two, so this
stays exact; the matrix may become less well equilibrated, and the analysis says so when it does).
`Update` carries no `(D, y)`, so after an `update` that changes `P` or `q` the problem's `structure`
(§5.1) would describe the old objective. No solver that runs a session reads `structure`: those are
the interior-point method, ADMM, splitting and the dual simplex (PLAN M10.5, M11.6). So
`withSession` drops `leastSquares` and `lasso` when it starts, keeping only `squares`, and its plan
never chooses 10.3 or 10.4 (§11.3). A `leastSquares` becomes a `Gram` term, and the `½λ₂‖·‖²` of an
elastic net a second term, `Weighted λ₂ Q` with `Q` the diagonal matrix of ones on the variables it
covers, so the terms always add up to the stored `P` and new weights cannot lose `λ₂`. An `update`
therefore never fails because of `structure`, and neither does `resolveWith` (§12.7), which runs on
a session. A test updates a problem whose first solve presolve would have reduced, so that the
reduction no longer holds, and requires `resolve` to pass the verifier.

`Settings` is a record with a default value and optics labels; its fields are the accuracy preset,
limits, the memory budget, an optional solver choice, a random seed (D21), and per-solver settings
records whose defaults are each documented with their source. The entry points for nonlinear,
global and black-box problems are in §14.10 and §14.9.

---

## 12. `nesterov-model` — the modelling language

### 12.1 What is checked, and when

Disciplined convex programming [DCP] is a set of sufficient rules for convexity: expressions are
built from atoms of known curvature, sign and monotonicity, and one composition rule decides the
curvature of the result. CVXPY checks the rules when a problem is solved (§3.5). Here they are
checked when the program is compiled:

| Property | Enforced by |
| :--- | :--- |
| An expression's curvature follows from the DCP rules | type index `c`, closed type families |
| Its sign, which the monotonicity of some atoms depends on | type index `g` |
| Shapes agree in every operation | type index `f`, a functor from `linear` |
| A variable is used only in the model that created it | type index `m`, a rank-2 region |
| An objective to minimize is convex; `≤` has a convex left and concave right side; `==` is affine | class constraints on the indices |
| Data used where a sign is required has that sign | sign-indexed `Data`, checked once at construction |
| A parameter is typed with its declared sign and given only to the linear operators and `param` (that it enters linearly is checked by `compile`, below) | `Param` accepted only by the linear operators and `param` (§12.7) |
| A solution is read only from a solved outcome, and only for expressions of that model; a dual only where the outcome has duals | the `Query` applicative, indexed by dual availability (§12.6) |

Not checked statically, and why: a matrix given as data being positive semidefinite (a runtime
witness, §12.4); an exponent's range when the exponent is a runtime value (a runtime witness);
models whose *structure* depends on runtime data (the dynamic interface, §12.8); whether a
parametrized model is DPP, which `compile` checks (§12.7, D29), and the signs of parameter values,
which `resolveWith` checks.

### 12.2 Expressions

```haskell
data Curvature = Constant | Affine | Convex | Concave
data Sign      = Zero | NonNeg | NonPos | AnySign
data Mono      = Inc | Dec | NonMono

type role Expr nominal nominal nominal nominal
newtype Expr m (f :: Type -> Type) (c :: Curvature) (g :: Sign) = Expr Term   -- constructor private
newtype Data   (f :: Type -> Type) (g :: Sign)                                 -- constants
```

`Expr` is a **phantom-indexed newtype over an untyped term** (D9). The typed atoms in `Nesterov.DCP`
are the only way to make one; the unchecked constructor lives in `Nesterov.DCP.Internal` (§2.6 rule
5). The alternative, a GADT with one constructor per atom, was set aside: the canonicalizer and the
dynamic interface want one untyped term, and the indices would have to be erased to share subterms.
Nonlinear models (§14.11) are a third user of the same term, which is why it lives in `nesterov` as
`Nesterov.Expr` (§2.1, D27). The cost of the choice is that the atom signatures are trusted. §16.5
removes most of that trust by checking every signature against an independent value-level
implementation of the same rules.

The composition rule, for an atom of curvature `k` that is monotone `m` in an argument of
curvature `c`:

```haskell
type family Comp (k :: Curvature) (m :: Mono) (c :: Curvature) :: Curvature where
  Comp k        m    'Constant = 'Constant
  Comp k        m    'Affine   = k
  Comp 'Affine  'Inc c         = c
  Comp 'Affine  'Dec c         = Flip c
  Comp 'Convex  'Inc 'Convex   = 'Convex
  Comp 'Convex  'Dec 'Concave  = 'Convex
  Comp 'Concave 'Inc 'Concave  = 'Concave
  Comp 'Concave 'Dec 'Convex   = 'Concave
  Comp k        m    c         = TypeError ('Text "DCP: a " ':<>: 'ShowType k ':<>: … )
```

with `Plus` for sums (convex plus concave is a `TypeError`), `Flip` for negation, `AddSign` and
`MulSign` for signs, and `SignMono` giving the monotonicity of a multiplication by a constant, or of
an atom such as a norm, from a sign. An atom with several arguments combines one `Comp` per
argument with `Plus`.

A sign of `'Zero` has no monotonicity that `Comp` can use: as `'NonMono` it rejects
`zeroData *^ convexExpr`, and as `'Inc` or `'Dec` it gives `zeroData *^ concaveExpr` or
`zeroData *^ convexExpr` a curvature other than `'Constant`, which `minimize` and `norm` then
reject. A product of a convex or concave expression with a zero constant, and a norm of one known to
be zero, are constant. So `SignMono` is defined only on the other three
signs, and the sign-dependent operators go through

```haskell
type family CompSign (k :: Curvature) (g :: Sign) (c :: Curvature) :: Curvature where
  CompSign k g     'Constant = 'Constant
  CompSign k g     'Affine   = k
  CompSign k 'Zero c         = 'Constant
  CompSign k g     c         = Comp k (SignMono g) c
```

The first two equations are `Comp`'s own and hold for every sign. They come first so that the family
reduces when `g` is a type variable: with the `'Zero` equation ahead of them, a helper such as
`Expr m f 'Affine g -> Objective m` that takes a `norm` would not compile, because GHC cannot rule
out `g ~ 'Zero`. Zero data times an affine expression is therefore `'Affine`, not `'Constant`.

**Checked** (2026-11-12, GHC 9.12.4, `linear` 1.23.3, a prototype of these families and five
atoms): the least-squares objective of §12.5 compiles; `minimize (negated (norm x))` is rejected
with "DCP: minimize needs a convex objective, but this one is Concave"; `norm x ^+^ negated (norm
x)` with "DCP: cannot add a Convex expression to a Concave expression"; and a norm of a convex
expression of unknown sign with "DCP: a Convex atom that is NonMono in this argument cannot take a
Convex argument". GHC reports each error at the place the index is demanded (the enclosing
`minimize`), not at the offending subexpression. PLAN M9.2 moves the report to the atom by giving
every atom a `Valid` constraint on its result.

### 12.3 Atoms

Each atom's Haddock gives its curvature, sign, monotonicity per argument, and the cone it
canonicalizes to. The first set, by cone:

| Cone | Atoms |
| :--- | :--- |
| none (affine) | sums, differences, negation, scaling, products with data, `sum`, `trace`, `diagonal`, `transpose`, indexing, stacking |
| `NonNeg` | `abs`, `pos`, `neg`, `max`, `min`, `norm1`, `normInf`, `sumLargest` |
| `SecondOrder` | `norm`, `quadrance`, `distance`, `qd`, `quadForm`, `quadOverLin`, `sqrt`, `geoMean`, `invPos`, `huber`, `square`, rational powers |
| `Exponential` | `exp`, `log`, `entr`, `klDiv`, `logSumExp`, `logistic`, `xlogx` |
| `Power` | `power` with a real exponent, `pnorm` |
| `Psd` | `lambdaMax`, `lambdaMin`, `nuclearNorm`, `sigmaMax`, `logDet`, `matrixFrac`, the constraint `≽` |

A quadratic form with affine argument stays in the objective's `P` (D1) and is not turned into a
cone.

### 12.4 Data and signs

`Data f g` is a constant of shape `f` with sign `g`. It is made by checking once:

```haskell
anySign :: (Shape f) => f Double -> Maybe (Data f 'AnySign)  -- Nothing on NaN or ±∞
nonNeg  :: (Shape f) => f Double -> Maybe (Data f 'NonNeg)
nonPos  :: (Shape f) => f Double -> Maybe (Data f 'NonPos)
lit     :: forall n. (KnownNat n) => Data Identity 'NonNeg          -- lit @2
litR    :: forall n d. (KnownNat n, KnownNat d, 1 <= d) => Data Identity 'NonNeg  -- litR @1 @2
psd     :: (Shape f) => Data (Compose f f) g -> Maybe (PsdData f)   -- by §5.1's psdMatrix, for quadForm
```

The constructors require `Shape f`, as `variable` and `psd` do, not only `Foldable f`. `Foldable`
admits `[]`, whose values of one type can have different lengths, so `constant d₁ ^+^ constant d₂`
would type-check with two lengths and the shape guarantee of §12.1 would be lost.

Every constructor rejects a value that is not finite, so a model's data passes `mkProblem`'s
finiteness check (§5.1). Canonicalization builds its `Problem` with `infinityBound = ∞`, so the
infinite-bound rule never fires on a model: a bound of `10²¹` in a model is a bound, not an error
and not a dropped row, and the map from constraints to rows (§12.6) is exact. A model can still fail
there, for instance on a dimension that only canonicalization fixes, so
`ModelOutcome a` has an `Invalid ProblemError` constructor beside those of `Outcome`.

Sparse data has the same type, built from triplets; a shape functor fixes the dimensions and the
storage is the builder's choice.

### 12.5 The operators of `linear`

Shapes are `linear`'s functors: `V2`, `V3`, `V4`, `V n` with a type-level `n`, and compositions of
them for matrices, which `linear` writes `m (n a)` and this library writes `Compose m n`. Data
enters as `linear` values (`V3 Double`, `V 10 (V3 Double)`), and solutions come back as them. A
shape needs `Traversable` and `Applicative`, which gives its dimension without a value.

**`linear`'s own operators cannot be reused on expressions, and the reason is structural** (D10).
They are homogeneous in the scalar: `(^+^) :: (Additive f, Num a) => f a -> f a -> f a`. An
expression's curvature and sign change across an operation (affine plus convex is convex), so the
two arguments and the result have three different types, which no `Num a` instance can express. And
`Num`'s `(*)` would have to multiply two expressions, which is not DCP. *Checked:* `x L.^+^ y` on a
`V3` of affine and a `V3` of convex scalar expressions is rejected with "Couldn't match type
'Affine' with 'Convex'".

So `Nesterov.DCP.Linear` exports **the same names, fixities and shapes with indexed types**, and
modelling code imports it in place of `Linear.Vector`, `Linear.Metric` and `Linear.Matrix`:

| `linear` | Here | Result curvature |
| :--- | :--- | :--- |
| `^+^`, `^-^`, `negated`, `sumV`, `zero` | `Expr m f c₁ g₁ -> Expr m f c₂ g₂ -> Expr m f (Plus c₁ c₂) …` | by `Plus`, `Flip` |
| `*^`, `^*`, `^/` | scalar `Data Identity k` with an `Expr` | `CompSign 'Affine k c` |
| `!*`, `*!` | `Data (Compose r f) k` with `Expr m f c g`, and the transpose form | `CompSign 'Affine k c` |
| `!*!`, `!!*`, `*!!`, `!!/`, `!+!`, `!-!` | data matrix with expression matrix; scalings; sums | as above |
| `dot` | `Data f k` with `Expr m f c g`, to a scalar | `CompSign 'Affine k c` |
| `norm` | to a scalar, `'NonNeg` | `CompSign 'Convex g c` |
| `quadrance` | to a scalar, `'NonNeg` | `CompSign 'Convex g c` |
| `distance u v`, `qd u v` | defined as `norm (u ^-^ v)` and `quadrance (u ^-^ v)`, to a scalar, `'NonNeg` | the rule above applied to the difference, whose sign is `SubSign g₁ g₂` and curvature `Plus c₁ (Flip c₂)`; so both arguments affine in general |
| `transpose`, `adjoint`, `trace`, `diagonal` | on `Expr m (Compose f f) c g` | unchanged |
| `identity` | no expression argument; a constant `Data (Compose f f) 'NonNeg` | `'Constant` |
| `lerp` | a `Data Identity` in `[0, 1]` (runtime witness) and two expressions | `Plus c₁ c₂` |
| `signorm`, `normalize`, `det`, `inv`, `cross`, `outer` | **not provided**: not convex or not DCP | — |

The fixities are `linear`'s (`infixl 6 ^+^`, `infixl 7 *^`, `!*`, …), so a formula reads the same:

```haskell
-- ‖A x − b‖₂ + λ ‖x‖₂, with λ ≥ 0
objective ::
  Data (Compose (V 10) V3) 'AnySign -> Data (V 10) 'AnySign -> Data Identity 'NonNeg ->
  Expr m V3 'Affine 'AnySign -> Objective m
objective a b lam x = minimize (norm (a !* x ^-^ constant b) ^+^ lam *^ norm x)
```

**Components.** `unpack :: (Shape f) => Expr m f c g -> f (Expr m Identity c g)` gives a `linear`
container of scalar expressions, so `linear`'s lenses, indexing and folds apply (`_x`, `_xy`,
`column`, through `lensVL`); `pack` is its inverse. The components of a convex vector are convex.

**Sizes known at run time** use `linear`'s `reifyDim`-style functions: the size becomes a type
variable in scope for the model.

`V n` is a boxed vector, which is fine for a model's description and wrong for its data at scale.
`Data` therefore stores constants unboxed or sparse internally, and converts from `linear` values
once.

### 12.6 Models and canonicalization

```haskell
variable  :: (Shape f) => Model m (Expr m f 'Affine 'AnySign)
nonNegVar :: (Shape f) => Model m (Expr m f 'Affine 'NonNeg)
psdVar    :: (Shape f) => Model m (Expr m (Compose f f) 'Affine 'AnySign)

(<=.) :: (IsConvex c₁, IsConcave c₂) => Expr m f c₁ g₁ -> Expr m f c₂ g₂ -> Model m (Dual m f)
(==.) :: (IsAffine c₁, IsAffine c₂)  => Expr m f c₁ g₁ -> Expr m f c₂ g₂ -> Model m (Dual m f)
(≽)   :: (IsAffine c₁, IsAffine c₂)  => Expr m (Compose f f) c₁ g₁ -> Expr m (Compose f f) c₂ g₂
      -> Model m (Dual m (Compose f f))

minimize :: (IsConvex c)  => Expr m Identity c g -> Objective m
maximize :: (IsConcave c) => Expr m Identity c g -> Objective m

data Duals = WithDuals | NoDuals                    -- an index of Query, used promoted

value :: Expr m f c g -> Query d m (f Double)
dual  :: Dual m f     -> Query 'WithDuals m (f Double)

solveModel :: Settings -> (forall m. Model m (Objective m, Query 'WithDuals m a))
           -> Result (ModelOutcome a)
```

`Query`'s index `d` says whether the solve that runs it has duals to give. `value` works under
either. `dual` needs `'WithDuals`, which only the convex entry points, `solveModel`, `compile` and
the Pareto functions (§14.11), accept. `solveMixed`, `solveNL`, `solveGlobalM` and `minimizeDC`
take `Query 'NoDuals` (§13.7, §14.11). A `Dual` handle can reach those models through `liftModel`
or `liftDCP`, which lift any `Model m a` including its constraints' handles, but it cannot be read
there. It can still be passed to `asMultiplier` (§14.11), whose result is a `Maybe`.

`maximize e` is canonicalized as `minimize (negated e)` into a `Problem` with
`sense = Maximize`, and the constant part of `e` goes into `offset` (§5.1), so the verifier's
objective values are those of `e` and `ModelOutcome` carries them as `Outcome` does. `(≽)` takes
affine sides only. Its sides need not be symmetric expressions: the constraint is on the symmetric
part, `(X + Xᵀ)/2 ⪰ 0` with `X` the difference, which is what canonicalization writes into the `Psd`
cone's scaled upper triangle.

`m` is quantified in `solveModel`, as `s` is in `runST`, so an expression or a dual handle cannot
leave its model, and `a` cannot mention `m`. `ModelOutcome a` has the shape of `Outcome` (§5.4):
`a` exists only under `Solved`.

**Canonicalization** (`Nesterov.Expr.Canon` in `nesterov`, D27; `solveModel` erases the indices
and calls it) turns the term into (P) by graph implementations [DCP, CVXPYRewriting]: each
atom contributes variables and cone constraints that describe its epigraph or hypograph, and the
DCP rules are exactly what makes the relaxation tight. The output is (P) with a map from model
variables to columns and from constraints to rows, for `value` and `dual`. The `Problem` is built
with `infinityBound = ∞` (§12.4), so `mkProblem` drops no row and the map stays valid.

- Terms carry a structural hash computed at construction, and the canonicalizer memoizes on it, so
  a subexpression used twice is canonicalized once. Sharing is recovered without `unsafePerformIO`
  or `StableName`.
- Matrices are assembled as triplets and built once into CSC.
- The canonicalizer records structure the classifier wants (§11.1) in the `Problem`'s `structure`
  field (§5.1): that the objective is a sum of squares, kept as `(D, y)` and never multiplied out
  first, and that a term is an ℓ₁ or elastic-net penalty. A constraint block that is a box is
  written as a `Box` block.
- A quadratic objective that is not one least-squares term goes into `structure` as `squares`, one
  term for each quadratic form kept in `P`, so `mkProblem` multiplies it out and a DCP model is never
  refused for the rounding of `DᵀD` (§5.1).

### 12.7 Parameters

`parameter :: (Shape f, KnownSign g) => Model m (Param m f g)` makes a symbolic constant with a
declared sign, which the model's `Params` records. A `Param` is accepted in exactly the positions
where a value enters `P`, `q`, `A` or `b` linearly, and nowhere else:

- as the coefficient of the linear operators of §12.5 (`*^`, `^*`, `!*`, `*!`, `dot`, `!*!` and
  their relatives), where it is typed by its declared sign exactly as a `Data` is, so DCP's sign
  rules see the declared sign;
- as an additive constant, through `param :: Param m f g -> Expr m f 'Constant g`.

It is not accepted by `^/`, `!!/` or `lerp`, whose coefficient enters as a reciprocal or needs a
runtime witness, nor by `psd` (a `quadForm` in a constraint puts `P^{1/2}` into `A`), nor by any
atom of §12.3 through `param`'s result: a `'Constant` expression is accepted by those atoms, so
`exp (param p)` type-checks. The types therefore make every parameter enter through a
linear-coefficient or constant position, but they do not see how many: `p₁ *^ (p₂ *^ x)` and
`p₁ *^ param p₂` are well-typed and bilinear in the parameters. A static check would need a fifth
index on every `Expr`, recording whether it holds a parameter, on every operator of §12.3–§12.5
(D29). Instead, DPP [DPP] is checked when `compile` runs, over the untyped term, by
`Nesterov.Expr.Param` as it builds the map, as CVXPY's `is_dpp` does: the value-level DCP check of
§12.8 is run again with every additive parameter, one that entered through `param`, read as
`'Affine` rather than `'Constant`, and a product whose two sides both hold parameters is refused. A
parameter that is the coefficient of a linear operator is still read as a constant of its declared
sign: read as `'Affine`, it would make `p *^ x` a product of two nonconstant expressions, which
§12.8 rejects. Either failure makes `compile` return `NotDpp` with the location of the term. The
types read `exp (param p)` as a constant, so `minimize (negated (exp (param p)))` compiles as a
program; with `p` affine its objective is concave, and it is `NotDpp`. A parameter inside a
nonlinear atom's affine argument is DPP: `sumSquares (d !* x - param y)` puts `y` into `q = −dᵀy`,
`norm (p *^ x)` puts `p` into `A`, and both compile. So does an argument that holds a parameter and
no variable, as in `max x (param p) <=. 1` or `exp (param p) <=. x`: `Canon` gives it an auxiliary
column `u` with the row `u = p`, so `p` enters `b`, and the atom's graph implementation sees only
variables.

A quadratic form kept in `P` (§12.3, D1) would break this when its argument's coefficients hold a
parameter. `sumSquares (p *^ x)` passes the rule above, but `P = p²I` is not affine in `p`. So when
the linear part of a quadratic form's argument `e = Dx − y` holds a parameter, `Canon` adds a column
block `t` with the equality rows `t = Dx − y` and puts `½‖t‖²` in the objective, with `P = I` on
`t`, as CVXPY's QP path does. The parameter then enters `A` linearly. A quadratic form whose `D`
holds no parameter stays in `P` as before. Its own `P` is then fixed, but a parameter that scales
the whole form from outside, as in `w *^ quadrance (d !* x ^-^ constant y)` or `w *^ quadForm sigma
x`, which `paretoWeighted` builds (§14.7), puts `w` into `P = 2w·DᵀD` linearly, and the map gives
the weights of `squares` (§5.1), from which the session forms `P`. A weight is never negative,
because DCP accepted the term on the declared signs and `resolveWith` checks them (below), so no
convexity test runs. The entries of such a `P` are written into the session's pattern even when `w =
0` makes them `0.0`, so the pattern stays fixed across `resolveWith` (§11.4). A product of `w` with
a parameter in `y` is a product of two parameters, and `NotDpp` as above. The objective's constant,
`½‖y‖²` here, can be quadratic in the parameters. It is not part of the affine map: `resolveWith`
evaluates it from the parameter values and passes it to the session as `offset` (§5.1, §11.4), since
it changes the reported objective and not the solve.

A model that passes is affine in its parameters in this sense, and `compile` canonicalizes it once
into a session (§11.4) plus an affine map from parameter values to `q`, `b`, the weights of `P`'s
terms and the values of `A`; `resolveWith` applies the map and re-solves, reusing the factorization
or its pattern:

```haskell
compile     :: Settings -> (forall m. Model m (Objective m, Params m p, Query 'WithDuals m a))
            -> (forall s. Compiled s p a -> ST s r) -> Either CompileError r
resolveWith :: Compiled s p a -> p Double -> ST s (Either ParamError (Result (ModelOutcome a)))

data CompileError = NotDpp Location | CompileSetup SetupError | NoSuchObjective Int | NoObjectives
data ParamError   = NotFinite Location | WrongSign Location Sign | WrongLength Int Int
```

DCP's verdict rests on the declared signs, so `resolveWith` checks every assignment before it
applies the map: a value that is not finite, or whose sign differs from its parameter's declared
sign, is a `ParamError` naming the parameter and the component, and nothing is solved.
(`WrongLength`, expected and given, `NoSuchObjective` and `NoObjectives` come only from the Pareto
functions of §14.11, whose vectors carry no length in their type.) Without the check, `lam *^ norm x
<=. 1` with `lam` declared `'NonNeg` and assigned `−5` would be a convex constraint canonicalized as
one, and `−5t ≤ 1, ‖x‖₂ ≤ t` holds for every `x`.

`Params m p` gathers the model's parameters into one `linear` container `p` (a record of shapes, or
a `V n`), so assignments cross the `forall m` boundary as plain `p Double` values, never as `Param`
handles. The session tag `s` is quantified as in `withSession` (§11.4), and `a` mentions neither
`m` nor `s`. The map is
computed by `Nesterov.Expr.Param` over the untyped term (D27). There a parameter is a numbered
leaf, so the convex–concave procedure (§14.7) uses the same machinery without the typed layer.
`compile` is deterministic: the same model gives the same map, bit for bit, with no dependence on
hashing order, parallelism or the random generator. The `Critical` check of §14.4 rebuilds the map
in the verifier and compares the subproblem it gives with the claim's exactly, so it relies on this.

### 12.8 The dynamic interface

`Nesterov.DCP.Dynamic` has `DExpr m f`, the same term with no curvature or sign index, a `Num`-free
set of the same operators, and

```haskell
check :: DExpr m f -> Either DcpError (SomeExpr m f)      -- curvature and sign as singletons
```

for models built from data: a coefficient whose sign is read from a file, a list of terms of
unknown length and kind. `DcpError` names the offending subterm and the rule it broke. Its
value-level rules are the second implementation that §16.5 compares the type families against.

`check` is a typed wrapper over `Nesterov.Expr.Convexity.check :: Term -> Either DcpError
(Curvature, Sign)` in `nesterov` (D27), which works on the bare term. That function is what the
nonlinear front end (§14.10), the global solver (§14.8) and the `.nl` path call.

---

## 13. Mixed-integer programming

Integer variables, and the constructs built on them, were moved into scope on 2026-12-03 (D16).
Their solvers live in `nesterov` under `Nesterov.Mixed.**`, because they add no dependency (D15).
They are scheduled after release 0.1, as milestones M13–M15 (§18).

### 13.1 What is covered

| Class | Relaxation | Node solver |
| :--- | :--- | :--- |
| MILP | LP | dual simplex (§10.5), warm-started from the parent's basis |
| Convex MIQP (`P ⪰ 0`) | QP | dual active set (§10.1) when small and dense; otherwise the interior-point method |
| Mixed-integer conic: second-order, exponential, power and semidefinite cones, with or without `P` | the conic form (P) | outer approximation over the MILP solver, or the interior-point method at each node (§13.5) |

On top of integer variables, the problem may have:

- **Semi-continuous variables** (`x = 0` or `l ≤ x ≤ u`, with `l > 0`) and **semi-integer
  variables** (the same, with `x` also integral).
- **SOS1 and SOS2 sets**: ordered sets of variables in which at most one, or at most two adjacent
  ones, are nonzero.
- **Disjunctive constraints.** One of several conic constraint blocks must hold:
  `∨ₖ (Aₖ x + sₖ = bₖ, sₖ ∈ Kₖ)`. An indicator constraint (`z = 1 ⇒ block`, with `z` binary) is
  the disjunction of the block and `z = 0`.

The continuous relaxation must be convex. A nonconvex `P` is found before the first node, by the
test of §5.1, and is `unsolved (Unsupported reason)` (§13.3), with a reason that says so. Nonconvex
MIQP, and integer problems with oracle constraints (§5.2), remain outside the scope.

### 13.2 The problem

```haskell
data MixedProblem = MixedProblem
  { relaxation   :: Problem              -- (P), §5.1
  , lower, upper :: Vector Double        -- variable bounds, ±∞ allowed
  , kinds        :: Vector VarKind
  , sos          :: [Sos]                -- Sos1 or Sos2, each with its variables and weights
  , disjunctions :: [Disjunction]        -- each a list of (A_k, b_k, K_k) blocks
  }

data VarKind = Continuous | Integer | SemiContinuous | SemiInteger

mkMixedProblem :: MixedData -> Either ProblemError MixedProblem
```

Variable bounds are kept beside (P), not encoded as its rows. Branching changes them at every node,
and each node solver takes them in its own form: as bounded variables in the simplex, and as a `Box`
block for the others. That block covers every variable that is integer or that branching or
tightening may bound, with `±∞` where it has no bound yet, and is put into the node problem when the
search starts, so `changeBounds` (§13.6) only changes the block's `l` and `u` and every dimension
stays fixed, except where a node branches on a disjunction (§13.4). `mkMixedProblem` checks the
integer bounds and rounds them inward. A semi-continuous variable must have a finite upper bound,
and an SOS weight vector must be strictly increasing. Each disjunct's variables must have finite
bounds, either given or derived by presolve, before a reformulation can be used; without them the
disjunction is branched on (§13.4).

### 13.3 Outcomes and the verifier

A mixed-integer solve has no short proof of optimality: the proof is the search tree. The outcome
therefore says exactly what was measured and what was only enumerated:

```haskell
data MixedOutcome
  = Optimal     Incumbent Bound Measures          -- relative gap within the setting
  | Feasible    Incumbent Bound StopReason Measures
  | Infeasible  Exhausted                          -- the search tree, with its rigour
  | Unbounded   DualCertificate Incumbent Measures -- a ray of the relaxation, and a feasible point
  | NoIncumbent Bound StopReason

data Bound  = Bound Double Rigour
data Rigour = Safe | WithinTolerance                -- see "Bound" below
```

- **The incumbent is verified in the original space.** Its integer variables are first rounded to
  integers. The verifier then checks every row and cone at the accuracy preset (§6.6), the variable
  bounds `lower ≤ x ≤ upper`, which `MixedProblem` keeps beside the rows (§13.2), at the same preset
  (for a semi-continuous or semi-integer variable, `x = 0` also passes, since its bounds are those
  of `l ≤ x ≤ u`), every SOS set and semi-continuous variable exactly given the rounded values, and
  that every disjunction has a disjunct whose rows and cones all hold at the preset. Before an
  incumbent is accepted, it is **polished**: the integer variables are fixed at their rounded
  values, each disjunction at a disjunct that holds, and the continuous problem is solved again.
  That solution is verified like any continuous outcome. A rounded point that fails is not an
  incumbent.
- **Every pruning bound records its rigour** (D17). A node's lower bound comes from a dual point of
  its relaxation, corrected for that point's measured dual residual, after
  [NeumaierShcherbina04]. With `x̃` and `z̃` the relaxation's primal and dual points, and `x` any
  feasible point of the node, so that `s = b − Ax ∈ K` and `l ≤ x ≤ u`:

  ```
  ½xᵀPx + qᵀx  ≥  −½x̃ᵀPx̃ − bᵀz̃ + r_dᵀx + z̃ᵀs,      r_d = Px̃ + Aᵀz̃ + q
  ```

  The inequality holds because `½xᵀPx ≥ x̃ᵀPx − ½x̃ᵀPx̃` when `P ⪰ 0`. The bound is the right side
  minimized over the node's box: `r_dᵀx` by interval arithmetic over `[l, u]`, and `z̃ᵀs` as below.
  At a singleton leaf of a convex MIQP it equals the optimum up to rounding; without the `P` terms
  it would not, because a quadratic objective leaves a gap that no dual point of the linear part
  closes.
  - Every quantity is computed with outward rounding (the one-ulp widening of correctly rounded
    operations, §14.3), in `Nesterov.LinAlg.Interval`, which M13.3 introduces and §14.3 reuses. A
    bound computed in round-to-nearest is not safe.
  - **`P`.** The inequality needs `P ⪰ 0` proved, not observed. Let `S` be the support of `P`,
    the columns with a nonzero entry; `P` is zero outside `S × S`, so only `P_SS` needs the proof.
    A floating-point Cholesky factorization of `P_SS + δI` that succeeds gives
    `L̃L̃ᵀ = P_SS + δI + E`, and with an outward-rounded bound `η ≥ ‖E‖₂` on its backward error
    that proves `P_SS = L̃L̃ᵀ − δI − E ⪰ −(δ + η)I`. The shift `δ` is chosen above `η`, so the
    factorization of a positive semidefinite `P` succeeds, and the bound uses `ε = δ + η`, not
    `δ`: a successful factorization of `P_SS + δI` alone does not prove `P_SS ⪰ −δI`. The bound
    then subtracts `½ε · max ‖x_S − x̃_S‖₂²` over the box. Restricting to `S` matters: a linear or
    auxiliary variable outside `S`, such as an epigraph variable with an infinite bound (§14.8) or
    a free continuous variable of a convex MIQP, would otherwise make this term infinite. The
    maximum is taken by interval arithmetic. The factorization is done once per problem, since
    branching changes only bounds. If
    the factorization fails, convexity is not proved, and the bound is `WithinTolerance`. When
    `P = 0`, these terms vanish.
  - **Cones.** On `Zero` blocks `s = 0`, and on `NonNeg` blocks `z̃` is clamped to `z̃ ≥ 0`, which
    is exact and makes `z̃ᵀs ≥ 0`. Every other block `b` keeps `z̃_b` as it is. An outward-rounded
    upper bound `d̄_b` on `dist₂(z̃_b, K_b*)` gives `z̃_bᵀs_b ≥ −d̄_b‖s_b‖₂` for `s_b ∈ K_b`, so the
    bound subtracts `d̄_b · sup ‖s_b‖₂` over the slack's interval bounds, which interval evaluation
    of `b − Ax` over the box gives. This holds for every cone of §5.3, given a `d̄_b` that is an
    upper bound. The distance to an approximate projection is not one: a Newton or eigenvalue
    projection `ỹ` can lie just outside `K_b*`, and then `‖z̃_b − ỹ‖₂` can be below the distance.
    So `d̄_b` is `‖z̃_b − y‖₂`, rounded up, for a point `y` that outward-rounded evaluation proves
    to be in `K_b*`:
    - `Box` and `SecondOrder`: `y` is the projection `ỹ` with its cone-defining entry (the `t`
      part) rounded up until the membership test, in `+`, `−`, `×` and `sqrt` with outward
      rounding, succeeds.
    - `Psd`: an approximate dual block can be outside `Psd` by much more than rounding, by the
      tolerance at `Medium` or `Low` and by any amount in a perturbed point, so a shift of the size
      of `η` would fail its Cholesky. The block is first projected, `ỹ = Π_Psd(z̃_b)` (§5.3), and
      `y = ỹ + (δ + η)I`, from a Cholesky of `ỹ + δI` with backward-error bound `η`, as for `P`
      above, with `δ` chosen above `η` and above the most negative eigenvalue the projection left
      to rounding. Then `d̄_b` is `‖z̃_b − ỹ‖_F + (δ + η)√k` for a `k × k` block, rounded up: the
      `√k` multiplies only the small shift, not the distance to the cone. If the factorization
      still fails, the block has no `d̄_b`, and the bound is `WithinTolerance`, as for `P`.
    - `Exponential`, `Power` and `GenPower`: membership needs outward-rounded `exp`, `log` and `pow`,
      which M17.2's per-platform `libm` error table gives. `y` is `ỹ` moved inward along the cone's
      interior direction until that evaluation proves membership. Before M17.2 these blocks have no
      `d̄_b`, and a bound or closure that involves one with `z̃_b ≠ 0` is `WithinTolerance`.

    The alternative, moving `z̃_b` itself into `K_b*` by adding the cone's identity element times
    `d̄_b`, as [Jansson08] does for `Psd`, is exact only when the cone's inradius at that element is
    one. It is one for `Psd` at `I` in the Frobenius norm (for `I/√k`, of norm one, it is `1/√k`),
    which is why the `Psd` case above shifts by `I`, but `1/√2` for `SecondOrder`. For example,
    `z̃ = (0, 1)` has `d̄ = 1/√2`, and `(1/√2, 1)` is still
    outside the cone. `Exponential`, `Power`, `GenPower` and `Box` have no identity element at all.
    A block with `d̄_b = 0` contributes nothing, whatever its slack bound. A term whose factor is
    exactly zero is left out of the sum rather than evaluated, so an infinite bound on the other
    factor never gives `0 · ∞`.
  - Bounding the correction needs finite variable bounds, from the data or from presolve's bound
    tightening. A node with a variable that is still free uses the verified dual objective of a
    `Solved` outcome. That is accurate to the tolerance, not rigorous, and the bound says so
    (below). Pruning on it is allowed, because free variables are common in practical models and
    a search that could not prune them would rarely finish, but its rigour reaches the outcome.

  A node is infeasible only when its relaxation returns a verified certificate. A relaxation that
  ends `Stopped` is branched on, never pruned. A certificate verified to `ε_inf` (§6.6) is not a
  proof: on `x₁ − (1 + 10⁻⁹)x₂ = 0, x₁ − x₂ = 1` over `[0, 2·10⁹]² ∩ ℤ²`, `z = (1, −1)` passes at
  `High`, yet `(10⁹ + 1, 10⁹)` is feasible. So closing a leaf on a certificate has a rigour of its
  own, by the same correction as the bound [NeumaierShcherbina04]. For a primal certificate `z̃`,
  with `NonNeg` entries clamped to `z̃ ≥ 0` and `d̄_b` as above, any `x` in the node's box with
  `Ax + s = b, s ∈ K` has `bᵀz̃ − (Aᵀz̃)ᵀx = z̃ᵀs ≥ −Σ_b d̄_b ‖s_b‖₂`. The closure is `Safe` when
  outward-rounded interval evaluation over the box proves
  `inf_x (Aᵀz̃)ᵀx − bᵀz̃ − Σ_b d̄_b · sup ‖s_b‖₂ > 0`, which contradicts it. Otherwise, in
  particular when a variable with a nonzero `(Aᵀz̃)ⱼ` is free, the leaf is still closed, because the
  search could not finish otherwise, and the closure is `WithinTolerance`.
- **`Bound`** is the smallest bound over the open nodes, with its rigour: `Safe` when every bound it
  rests on was corrected as above and every leaf closed as infeasible was closed `Safe`, since a
  leaf closed wrongly could hold the optimum; `WithinTolerance` when one bound came from the
  free-variable fallback or one closure was `WithinTolerance`.
  The reported gap is computed from `Bound` and the verified incumbent, without `offset` (below),
  and every outcome that carries a `Bound` carries its rigour, so a gap that is only as good as a
  tolerance is never reported as proven (D19).
- **Objective values and bounds are the user's.** The search minimizes, without `offset`, and the
  inequality above bounds that objective from below. `verifyMixed` reports the `Incumbent`'s
  objective value and the `Bound` as §5.1 reports a `Solution`'s: the bound is mapped back through
  the constants of the root's `Inverse`s, `offset` is added, both rounded outward, and with
  `sense = Maximize` the result is negated, so there `Bound` is an upper bound. An infinite bound is
  never negated: `−∞` means "no bound" in either sense.
- **The gap is measured without `offset`**, as the scale of the continuous gap is (§5.1). With `v`
  the incumbent's value and `β` the bound, both mapped back through the `Inverse`s to the original
  space but before `offset` is added and any `Maximize` negation, the absolute gap is `v − β` and
  the relative gap `(v − β)/|v|`, which is `0` when `v = β` and `∞` when only `v` is zero. Including
  `offset` would let a constant decide the verdict: with `offset = 10⁹`, an incumbent about `10⁵`
  from the bound would pass the default relative gap of `10⁻⁴`. The search's stopping test and
  `verifyMixed` use this same definition, on original-space values, so the constants that presolve
  moves out of the objective do not matter either. HiGHS and Gurobi include the constant, so with a
  large `offset` their gaps differ from this one, and the `Report` gives both `v − β` and `offset`.
- **`Infeasible` carries `Exhausted`**, not a certificate: the node count, the reason each leaf was
  closed, and a `Rigour`. An infeasible search has no incumbent, so no finite bound can prune a
  node, and every leaf was closed by a verified certificate (or, in the global search, by an
  outward-rounded bound tightening that emptied its box, §14.8, which is `Safe`). `Exhausted` is `Safe` when every
  closure was `Safe` (above), and `WithinTolerance` when any was not, so an infeasibility that
  rests on a tolerance is never reported as proven (D19). The enumeration itself
  is not checked again. The `Accuracy` of §5.4 does not apply, and the type says so.
- **The search does not build its outcome.** `Nesterov.Verify` does, as for `Outcome` (§15.2):
  `verifyMixed` takes the search log (each leaf with the certificate or bound that closed it, the
  open nodes' bounds and the polished incumbent's claim), verifies the incumbent, and checks what is
  cheap to check: that every leaf has a verified certificate or a bound no better than the incumbent
  (so, with no incumbent, a certificate or an emptied box), that each certificate closure's rigour is the one its
  interval check gives, and that each `Rigour` is the weakest of those it rests on. A front end with
  no solver for a problem, or a problem that lacks what its solver needs, uses
  `unsolved :: Reason -> MixedOutcome`, which gives `NoIncumbent` with the bound `−∞`, `Safe`
  because it claims nothing, and `Unsupported` with the plan's reason (§5.4).
- **`Unbounded`** is reported for MILP and MIQP only, and only when the proof is exact. For rational
  data, an integer-feasible point and a ray of the relaxation prove that the mixed-integer problem
  is unbounded, because the integer hull has the relaxation's recession cone [Meyer74]. `Double`
  data is rational, but a ray verified to the tolerance `ε_inf` is not a ray: a nearly singular
  system can pass it when the integer feasible set is a single point. So the ray is rounded to a
  rational vector and checked **exactly**, in rational arithmetic on the `Double` data: `Ad` in the
  recession cone of the rows, `dⱼ ≥ 0` where `lowerⱼ > −∞` and `dⱼ ≤ 0` where `upperⱼ < ∞` (the
  recession cone of the bounds, which are not rows), `qᵀd < 0`, and for MIQP `Pd = 0`. Without the
  bound conditions, `min −x` over a binary `x` with no rows would pass `d = (1)`. The proof also
  does not cover the constructs that the relaxation leaves out, so `Unbounded` is never reported
  when the problem has SOS sets, semi-continuous or semi-integer variables, or disjunctions. In
  every other case, and for conic problems, where the same pair proves nothing, the search continues
  or stops with `Feasible`.
- **Cuts are not trusted for feasibility.** The incumbent is checked against the original rows,
  never against rows added by cuts. An invalid cut can therefore cost optimality, which shows as a
  wrong `Bound`, but it cannot produce an infeasible answer. §13.4 limits how cuts are made.

`Report` (§5.4) adds the node count, the cuts added by family, the source of each incumbent (a
relaxation, a heuristic by name, or the user's start) and the history of the gap.

### 13.4 Presolve and reformulation

At the root only, and each reduction invertible for points (§6.5) [Achterberg20]:

| Reduction | Default |
| :--- | :--- |
| Round integer bounds; tighten bounds through rows, rounding inward for integers | on |
| Coefficient tightening on rows with integer variables | on |
| Dual fixing, and fixing by reduced cost against the incumbent | on |
| Clique detection on binary variables, into a clique table that cuts and probing share | on |
| Probing on binary variables, with a work limit | on |
| The continuous reductions of §6.2 on continuous columns | on |

A reduction that is valid only for integral points (rounding, coefficient tightening) is undone
for the incumbent but has no inverse for duals. A mixed-integer outcome has no duals, so nothing is
lost.

**Disjunctions** are handled in one of three ways, chosen per disjunction by size:

1. **Branching** on the disjuncts, the way SOS sets are branched on. This is always available, and
   it is the only treatment used when a variable of a disjunct has an infinite bound. Until a node
   has chosen a disjunct, the disjunction is left out of its relaxation, which stays valid. A child
   adds its disjunct's rows and cones, with the auxiliary variables that occur only there, so its
   dimensions change and the node solver's session is rebuilt (§13.6).
2. **Big-M**, with constants computed from the variable bounds, never given by the user. It is used
   only when those constants are below a limit (default `10⁴` times the largest row norm), because
   large constants are the classic source of numerical failure in MIP.
3. **The convex hull** through the perspective of each conic disjunct [Balas79, CeriaSoares99]. It
   is exact for bounded disjuncts and stays conic, since the perspective of a cone constraint is a
   cone constraint. It is used when the disjunction is small, because it copies the variables once
   per disjunct.

Semi-continuous and semi-integer variables become a binary and two bounds only if that is requested.
By default they are branched on directly, which needs no new variable.

### 13.5 Branch and cut

The search follows [Achterberg07] and the design of HiGHS's MIP solver (§3.4).

- **One `step` is one node** (§1.4). The search is therefore interruptible, resumable, and as
  deterministic as the rest of the library (D13). Its node counts are goldens. Heuristics that
  randomize use a generator seeded from the settings.
- **Nodes** store bound changes relative to their parent, together with the parent's basis or
  active set for the warm start. Node selection is best bound, with plunging: after branching, the
  search dives into a child until the dive's bound is worse than the best by a set fraction.
- **Branching:** reliability pseudo-costs, initialized by strong branching with an iteration limit
  [AchterbergKochMartin05]. SOS sets are split on a weighted position [BealeTomlin70]. A
  semi-continuous variable is split into `x = 0` and `l ≤ x ≤ u`. A disjunction is split into its
  disjuncts.
- **Cuts**, separated in rounds at the root and sparingly in the tree: Gomory mixed-integer cuts
  from the simplex tableau [Gomory60], mixed-integer rounding [MarchandWolsey01], knapsack covers,
  cliques from the clique table, and implied bounds. Each cut passes **safety checks** before it is
  added:
  - The cut is scaled.
  - A coefficient below `10⁻¹²` times the largest is removed, and the right-hand side is relaxed by
    the most that coefficient could contribute over the variable's bounds.
  - The ratio of the largest to the smallest coefficient must be at most `10⁶`.
  - A cut that cuts off the incumbent is discarded and counted as a set-back (§6.7).
- **Primal heuristics:** simple and shift rounding, fractional and coefficient diving, the
  feasibility pump [FGL05], and RINS [DRL05]. Each runs with a work limit. Every point a heuristic
  proposes goes through the incumbent verification of §13.3.
- **Mixed-integer conic**, by two algorithms selected by `plan` (§13.6):
  - **Outer approximation with conic certificates** [Pajarito]. A MILP master over a polyhedral
    outer approximation of the cones is solved by this section's own MILP search. At each integer
    point it proposes, the continuous conic subproblem is solved with the integers fixed, and the
    subproblem's dual (or its certificate, if infeasible) gives `K*` cuts that are valid for the
    whole problem. Second-order cones are disaggregated first [LYBV16]. It is the default, because
    the master keeps the simplex's warm starts.
  - **Branch and bound with the interior-point method at the nodes** [Bonmin08]. It is used for
    small problems, and when outer approximation stalls (a set-back of §6.7). Semidefinite cones,
    whose polyhedral approximations converge slowly, start here when the PSD blocks are small.
- A user's start point, if given, is verified like any heuristic's and, if it passes, becomes the
  first incumbent.

### 13.6 The front end and settings

Classification (§11.1) adds the variable kinds, the SOS sets and the disjunctions. The capabilities
of §11.2 gain a column for node solvers. A solver offers itself as a node solver if it warm-starts
from changed bounds (dual simplex, active set), or if it is the interior-point method, which does
not but certifies infeasible nodes. The active set has no session (§11.4): it is meant for small
dense QPs, so as a node solver it is set up at each node, at the cost of one small dense
factorization, and warm-started from the parent's active set. `plan` puts one rule before those of
§11.3: integer, SOS, semi-continuous or disjunctive structure selects branch and cut, and §11.3's
rules then choose the node solver for the relaxation's class.

`MixedSettings` extends `Settings` (§11.4):

| Setting | Default | Source |
| :--- | :--- | :--- |
| Relative gap | `10⁻⁴`, measured without `offset` (§13.3) | HiGHS's `mip_rel_gap` and Gurobi's `MIPGap` |
| Absolute gap | `10⁻⁶` | HiGHS's `mip_abs_gap` |
| Integrality tolerance | `10⁻⁶`, applied before rounding and polishing | HiGHS's `mip_feasibility_tolerance` |
| Node limit, time limit | none | |
| Big-M limit for disjunctions | `10⁴` × the largest row norm | this design (§13.4) |

The defaults are checked against each solver's documentation in PLAN M0.9's way, and each is
documented at the setting (§22.3 item 4). Sessions (§11.4) gain `changeBounds`, which keeps every
dimension because it changes only the `l` and `u` of a `Box` block the session's problem already
has (for branch and cut, the one of §13.2) and the bounds of the simplex's bounded variables, and
returns an `UpdateError` for a variable with no such row, and `addRows`, which does not: `addRows`
is offered only by a session of the dual simplex, whose basis and LU grow by rows by design (§10.5).
It is a separate type, `SimplexSession
s`, so a session of a solver with a fixed workspace has no `addRows` to call. Another solver's
session is rebuilt to add rows. The search uses both internally, and a user can use them to re-solve
after a change. A re-solve reuses the last incumbent as a start.

### 13.7 In the modelling language

Integrality changes no DCP rule, because the rules are about the relaxation. An integer variable is
an ordinary affine expression. What changes is the model and its outcome:

```haskell
intVar     :: (Shape f) => MixedModel m (Expr m f 'Affine 'AnySign)
boolVar    :: (Shape f) => MixedModel m (Binary m f)                     -- bounds [0, 1]
semiCont   :: (Shape f) => Data f 'NonNeg -> Data f 'NonNeg -> MixedModel m (Expr m f 'Affine 'NonNeg)
semiInt    :: (Shape f) => Data f 'NonNeg -> Data f 'NonNeg -> MixedModel m (Expr m f 'Affine 'NonNeg)
sosVar     :: (Shape f) => MixedModel m (SosVar m f)                     -- variables for sos1, sos2
sos1, sos2 :: SosVar m f -> Data f 'AnySign -> MixedModel m ()           -- variables, weights
disjunction :: [Model m ()] -> MixedModel m ()       -- each disjunct is a block of DCP constraints
implies     :: Binary m Identity -> Model m () -> MixedModel m ()        -- z = 1 ⇒ block

binary       :: Binary m f -> Expr m f 'Affine 'NonNeg   -- the variable as an expression
unpackBinary :: (Shape f) => Binary m f -> f (Binary m Identity)   -- components, for implies
sosExpr    :: SosVar m f -> Expr m f 'Affine 'AnySign

liftModel  :: Model m a -> MixedModel m a
solveMixed :: MixedSettings -> (forall m. MixedModel m (Objective m, Query 'NoDuals m a))
           -> Result (MixedModelOutcome a)
```

Integer constructs exist only in `MixedModel`, so a continuous model cannot acquire one by accident,
and `solveModel`'s outcome keeps its shape. `Binary m f` and `SosVar m f` are abstract handles on
variables, made only by `boolVar` and `sosVar` and read as expressions through `binary` and
`sosExpr`. The lowering of `implies z block` to `disjunction [block, z = 0]` (§13.1) is sound only
when `z` is one binary variable: for a continuous `z ≥ 0`, a constant, or `b₁ + b₂`, it means
`z ≠ 0 ⇒ block`, which is not `z = 1 ⇒ block`, and the reformulations of §13.4 assume
`z ∈ {0, 1}`. So `implies` takes a `Binary m Identity`, not an expression, and `unpackBinary` gives
the components of a vector of binaries as handles, which §12.5's `unpack` on `binary z` would not.
SOS constraints are likewise on variables, not on expressions (§13.2). A disjunct may hold any DCP
constraint, but canonicalizing a nonlinear atom adds auxiliary epigraph variables that appear only
in that disjunct, and the reformulations of §13.4 need them bounded. `compileMixed` and
`solveMixed` give each auxiliary variable the bounds of the expression it stands for, by interval
evaluation over the model variables' bounds (§14.3), as §14.8 does for epigraphs. When those are
not finite, the disjunction is branched on, which needs no bounds, and the `Report` names the
disjunct and the atom, because branching is usually the slower treatment. A node bound that rests on
such a free variable is `WithinTolerance` (§13.3). Until interval evaluation exists (M17), every
disjunction with a nonlinear atom is branched on. So
`disjunction [norm x <=. 1, norm (x ^-^ c) <=. 1]` is solved even when `x` has no bounds.
Constraints in a `MixedModel` return no `Dual` handle, because a mixed-integer solution has no
duals. A DCP constraint lifted by `liftModel` does return one, but `solveMixed` takes
`Query 'NoDuals`, so `dual` cannot be applied to it (§12.6). `MixedModelOutcome a` has the shape of
`MixedOutcome`, plus `Invalid ProblemError` as `ModelOutcome` has: `a` exists under `Optimal`,
`Feasible` and `Unbounded`, and in every case it is read from the polished incumbent.

Parameters (§12.7) are declared with `parameter` through `liftModel`, and checked as in §12.7:
DPP at compile time, sign and finiteness at each assignment. `compile` and `resolveWith` are typed
for `Model`, `Settings`, `Query 'WithDuals` and `ModelOutcome`, so the mixed-integer forms are
their own functions:

```haskell
compileMixed     :: MixedSettings
                 -> (forall m. MixedModel m (Objective m, Params m p, Query 'NoDuals m a))
                 -> (forall s. CompiledMixed s p a -> ST s r) -> Either CompileError r
resolveMixedWith :: CompiledMixed s p a -> p Double
                 -> ST s (Either ParamError (Result (MixedModelOutcome a)))
```

`compileMixed` turns off every value-dependent part of §13.4, as `withSession` turns off presolve
and the dualizer (§11.4): coefficient tightening, probing, clique detection, dual and reduced-cost
fixing and bound tightening through rows depend on the values a later assignment changes, and a
Big-M constant depends nonlinearly on the parameters and could pass the limit of §13.4 on one
assignment and not on the next. Disjunctions are therefore branched on or, when bounded, put in the
convex hull, never Big-M. The hull's coefficients contain the variable bounds, so a disjunct with an
auxiliary variable whose interval bound (above) depends on a parameter is branched on too: that
bound is not known at `compileMixed` and is not affine in the parameters. The reductions that remain
are those that depend only on the pattern and the integrality (rounding the declared bounds of
integer variables). `resolveMixedWith` applies the map and searches again. It keeps the node
solvers' sessions and offers the last incumbent, re-verified under the new values, as a starting
candidate; it keeps no bound or pruning decision from the previous search, since those depended on
the old values. For the same reason it removes from the node solvers' sessions every row the
previous search added through `addRows` (§13.6), such as cuts, which were valid only for the old
values, and restores the bounds that search changed through `changeBounds`.

### 13.8 Formats

`nesterov-io` reads and writes integrality in MPS (`MARKER INTORG`, and the `BV`, `LI`, `UI`, `SC`
bounds) and its `SOS` section; integrality in CBF (`INT`); and indicator constraints in neither,
since neither format has them. An LP-format reader is not planned.

### 13.9 Testing and benchmarks

- **The verifier** gains the incumbent checks of §13.3, tested like the rest of it (§16.2) on
  hand-built points: one non-integral within and one beyond the tolerance, a violated SOS2 set, a
  semi-continuous variable inside `(0, l)`, and a point that satisfies no disjunct, linear or conic.
- **Safe bounds:** for random LPs and convex QPs with bounded variables, and small conic problems
  with `SecondOrder`, `Psd` and `Box` blocks, the safe bound never exceeds the exact
  optimum, rational where the problem allows, including when the dual point is perturbed out of
  `K*`. At a singleton leaf of a convex QP the bound equals the optimum up to rounding.
- **Brute force:** for random problems with at most twelve binary variables, enumeration with the
  continuous solver gives the exact optimum. The search must reach it, or report a `Bound` and an
  incumbent that bracket it.
- **Metamorphic** (§16.2): the outcome kind and objective are unchanged by permuting variables,
  scaling continuous columns by powers of two, adding a redundant integer variable, and switching
  presolve, cuts or heuristics off.
- **Corpus** (§16.3): the small public instances that Primal reports (§3.7), such as `flugpl`, `gt2`,
  `p0201`, `syn05m`, `batchdes` and `ex1223a`, with their known optima.
- **Sets** (§17.2): a fixed subset of MIPLIB 2017 [MIPLIB2017], chosen by size and by HiGHS's
  solve time, plus the classic small instances; the convex MIQP instances of QPLIB [QPLIB]; the
  mixed-integer instances of CBLIB [CBLIB]; and the two MIP problems of [CVXPYBench]. Each subset is
  chosen once, before measurement, and recorded in `bench/PINS` (§17.3).
- **Metrics:** problems solved within the time limit; the shifted geometric mean of time, with a
  10-second shift as in MIPLIB's convention; the gap at the limit for unsolved problems.
- **References** (§17.4): HiGHS and SCIP for MILP and MIQP, Pajarito for mixed-integer conic, and
  Primal (§3.7) for all three. Every reference's incumbent passes through this library's verifier
  before it is counted.

---

## 14. Nonconvex optimization

Nonconvex optimization was moved into scope on 2026-12-09 (D18), after release 0.2. It covers local
nonlinear programming, the methods that build on convex solves, global optimization and black-box
methods. The local and global solvers live in `nesterov` (`Nesterov.Solver.NLP.**`,
`Nesterov.Sequential.**`, `Nesterov.Global.**`), the black-box methods in `nesterov-blackbox`
(§2.1, D23).

### 14.1 What is covered

| Class | Methods | Claim (§14.4) |
| :--- | :--- | :--- |
| Smooth unconstrained or bound-constrained, nonconvex | Trust region; the line-search methods of §9 | local |
| Nonlinear least squares | Gauss–Newton and Levenberg–Marquardt, with robust losses | local |
| Smooth constrained (NLP) | Interior point with a filter line search; SQP | local |
| Difference of convex functions | The convex–concave procedure over the convex core | local (critical point) |
| Several convex objectives | Weighted sums and ε-constraints over the convex core | each point as its convex solve |
| Factorable nonconvex, continuous or mixed-integer (QCQP, polynomial, MINLP) | Spatial branch and bound with convex relaxations; Shor and moment bounds | global, with a gap |
| Any of the above, without a global proof | Multistart with local solves | local, best of several |
| Black box, cheap to evaluate | Nelder–Mead, BOBYQA, COBYLA, CMA-ES, differential evolution | none beyond the observed values |
| Black box, expensive or noisy | Bayesian optimization | none beyond the observed values |

Still out of scope: §21.10.

### 14.2 Problem forms

Four forms, by how much structure the solver can see:

```haskell
-- Functions with derivatives from the user or from §14.3. Smooth (§5.2) is the case m = 0.
data Nonlinear = Nonlinear
  { dim, rows   :: Int
  , lower, upper :: Vector Double                                   -- variable bounds, ±∞
  , rowLower, rowUpper :: Vector Double                             -- l ≤ c(x) ≤ u, ±∞
  , sense       :: Sense                                            -- as §5.1: Maximize if f is negated
  , objective   :: forall s. MVec s -> ST s (Eval Double)           -- f(x), minimized
  , gradient    :: forall s. MVec s -> MVec s -> ST s (Eval Double) -- x, ∇f out; returns f(x)
  , constraints :: forall s. MVec s -> MVec s -> ST s (Eval ())     -- x, c(x) out (rows)
  , jacValues   :: forall s. MVec s -> MVec s -> ST s (Eval ())     -- x, J's values out (nnz)
  , jacobian    :: Pattern
  , hessian     :: Maybe LagrangianHessian                          -- pattern and values of ∇²L, or none
  , structure   :: NLStructure  -- the user's declarations: linear rows (A, b), convex f; none by default
  }

-- Nonlinear least squares (§14.6): minimize ½ Σ ρ(rᵢ(x)²) over the bounds.
data Residuals = Residuals
  { dim, residuals :: Int
  , lower, upper :: Vector Double                                   -- variable bounds, ±∞
  , residual    :: forall s. MVec s -> MVec s -> ST s (Eval ())     -- x, r(x) out
  , jacValues   :: forall s. MVec s -> MVec s -> ST s (Eval ())     -- x, J's values out (nnz)
  , jacobian    :: Pattern
  , loss        :: Loss              -- Squared, Huber δ, Cauchy, SoftL1, Arctan, or a user's ρ, ρ', ρ''
  }

-- An expression graph (§14.3): everything above, derived; plus structure for §14.8.
data NonlinearProblem = NonlinearProblem { graph :: Expr.Graph, kinds :: Vector VarKind, ... }

-- No functions at all: evaluation is the caller's (§14.9).
data BlackBox = BlackBox
  { space       :: Vector Dimension      -- continuous [l, u], integer [l, u], or categorical with k levels
  , constraints :: Int                   -- black-box constraint values returned with each observation
  , noise       :: NoiseModel            -- none, known variance, or to be learned
  }
```

`Residuals` keeps `r` and `J` apart, which Levenberg–Marquardt needs and a scalar objective would
hide; its derivatives are `f = ½ Σ ρ(rᵢ²)` and `∇f = Jᵀ(ρ'(r²) ∘ r)`, so it is verified as a
`Nonlinear` with bounds only (§14.4). `mkNonlinear` and `mkResiduals` check dimensions, patterns and
bounds, as `mkProblem` does (§5.1). A `Nonlinear`'s `structure` holds what the oracle cannot
show: that the rows are linear, with their `A` and `b`, which `mkNonlinear` checks against
`constraints` and `jacValues` at the start point, and that `f` is convex, which no test can check
and the user asserts. It selects §9.2's equality-constrained Newton (§14.6); a `NonlinearProblem`
fills it from its graph. Values and
derivatives are separate calls with separate output buffers, so a filter line search (§14.6) that
rejects a trial point pays for `f` and `c` only, never for `J`. Every call returns `Eval`, so a
point outside the domain is `OutOfDomain` (§14.3), never a NaN. A
`NonlinearProblem` compiles to a `Nonlinear` for the local solvers. Its graph is kept for the global
solver, which needs to see every operation.

### 14.3 Expressions and derivatives

The untyped term of §12.2 is `Nesterov.Expr` in `nesterov` (D20, D27), with its value-level DCP
check and canonicalizer. The typed DCP layer wraps it. Nonlinear models (§14.11) build it directly,
and the `.nl` reader produces it.

- **Atoms.** Those of §12.3 plus the nonconvex ones: products and quotients of expressions, integer
  and real powers, `sin`, `cos`, `tan`, `atan`, `tanh`, `sqrt`, `exp`, `log`, `abs`, `min` and
  `max`. Each atom declares its domain, its derivatives, its interval extension, its convexity on
  an interval (for §14.8) and whether it is smooth. `abs`, `min` and `max` are marked nonsmooth. A
  local solver warns when it is given them.
- **Normal form.** `Nesterov.Expr`'s smart constructors, which every builder goes through (the
  typed layer, `NExpr`'s `Num`, `Fractional` and `Floating` instances, `linear`'s operators over
  `NExpr`, the `.nl` reader), put the term in one form, so the DCP check (§12.8) and rule 4's
  sum-of-squares recognizer (§14.10) see the same atoms whichever way the user wrote them: a
  product with a constant on either side is the constant scaling that `*^` builds (§12.5), a
  quotient by a constant is a scaling by its reciprocal when that is finite (a quotient by `0`, or
  by a constant so small that its reciprocal overflows, stays a quotient, so that §14.3's domain
  rule sees it and no infinite coefficient enters the term), a product of a term with a
  hash-identical term and an integer power `2` are the `square` atom (§12.3), constant summands are
  gathered into one constant, and `negate` is a scaling by `−1`. Without it, `Linear.Matrix.!*` over
  `NExpr` multiplies through `Num`'s `(*)`, and `e ^ 2` expands to `e * e`, which the DCP check
  would read as products of two expressions, so idiomatic least squares in an `NModel` would miss
  rules 2 and 4. A property test builds random affine and quadratic terms both through the typed
  atoms and through `Num` and requires equal hashes.
- **Hash-consed graph.** Terms are already hashed for memoization (§12.6). The graph is the term
  with shared subterms identified, ordered topologically once.
- **Reverse mode** [Griewank08] on a tape in `ST`: a forward sweep writes values into a preallocated
  array, and a reverse sweep accumulates adjoints. Re-evaluation at a new point allocates nothing.
  The gradient costs a small constant times the function, as [Griewank08] bounds it, and a
  benchmark checks the ratio.
- **Sparse derivatives.** The Jacobian's pattern comes from the graph. Its values come from
  forward or reverse sweeps compressed by a coloring of the pattern. The Hessian of the Lagrangian
  is computed by forward-over-reverse Hessian–vector products compressed by a star coloring
  [Gebremedhin05]. Patterns are computed once per problem.
- **Interval evaluation** of every atom with outward rounding. `+`, `−`, `×`, `÷` and `sqrt` are
  correctly rounded in IEEE 754, so widening their result by one unit in the last place encloses the
  exact one. The transcendental functions (`exp`, `log`, `sin`, `cos`, `tan`, `atan`, `tanh`, real
  powers) come from the platform's libm and are not correctly rounded, so each is widened by its
  own bound in ulps, from a table per platform and libm version that a test checks against
  evaluation in higher precision. Composite atoms are evaluated as their elementary operations. An
  atom with no bound in the table on the current platform has no interval extension, and a global
  solve that needs it is refused (§14.8). It serves §14.5's analysis and §14.8's relaxations.
- **Domain errors.** Evaluating outside an atom's domain (the log of a negative number) gives a
  value, `OutOfDomain`, never a NaN in an iterate (§4.6 rule 5). The line searches treat it as a
  failed trial point.

Haskell functions are not differentiated (§0.2). The `ad` package for the oracle form is
D-deferred-17.

### 14.4 Outcomes and the verifier

One outcome type per grade of claim (D19):

```haskell
data LocalOutcome
  = LocallyOptimal    Order Accuracy LocalSolution Measures   -- KKT conditions verified
  | LocallyInfeasible InfeasiblePoint Measures                -- stationary for the constraint violation
  | BelowLimit        LocalSolution Measures                  -- feasible, objective below the limit
  | Stopped           StopReason BestIterate Measures
  | Refused           SetupError                              -- a named solver (§5.4) or multistart refused

data Order = Critical | FirstOrder | SecondOrder

data BlackBoxOutcome
  = BestFound  Evaluated History StopReason  -- the best feasible or least-violating observation
  | NoneFound  History StopReason            -- no evaluation completed: all Failed, or stopped

-- point, value, constraints, noise sd
data Evaluated = Evaluated Point Double (Vector Double) (Maybe Double)
```

Global search returns `MixedOutcome` (§13.3) unchanged. Its `Bound` is `Safe`, or `WithinTolerance`
when it rests on the free-variable fallback of §14.8, and its incumbent is verified. Its `Unbounded`
constructor is not produced for nonlinear problems, because a ray and a point prove nothing there.

- **`LocallyOptimal FirstOrder`**: the verifier measures, in the original space, the KKT
  conditions: stationarity of the Lagrangian, primal feasibility of rows and bounds, complementarity
  of the multipliers, and their signs. Each is relative to the magnitudes of its terms, as in §6.6,
  at the accuracy preset. A `LocalSolution` holds `x`, the objective value, the row multipliers and
  the bound multipliers. The value is reported in the `Nonlinear`'s `sense`, negated for `Maximize`,
  as §5.1 does for (P); a `NonlinearProblem` that maximizes compiles to the negated `f` with
  `sense = Maximize`, and a constant in the objective is part of `f`. The oracle form `f + g` (§5.2)
  has no rows, and its test is split by units:
  - **Primal:** `x ∈ dom g`, measured as `dist(x, dom g)` against `1 + ‖x‖∞`.
  - **Dual:** with `x̄` the projection of `x` onto `dom g` and `w = −∇f(x̄)`, two tests. Dual
    feasibility: `dist(w, dom g*)` against `ε_abs + ε_rel·‖∇f(x̄)‖∞`. Complementarity: the
    Fenchel–Young gap `g(x̄) + g*(v) − ⟨v, x̄⟩ ≥ 0` at `v = Π_{dom g*}(w)`, against `ε_abs + ε_rel`
    times the largest magnitude of its three terms, where a product with a factor exactly zero
    is zero even beside an infinite bound, never `0 · ∞`; for a separable `g`, coordinate by
    coordinate, so a large coordinate cannot hide a small one. The gap is zero exactly when
    `v ∈ ∂g(x̄)`. The three terms are taken in the term's own centred coordinates: for a translated
    term `g(x) = h(x − c)` they are those of `h(y) + h*(v) − ⟨v, y⟩` at `y = x̄ − c`, and for a box
    the gap is the complementarity below, tested directly. In `x̄`'s coordinates `g*(v)` and
    `⟨v, x̄⟩` both carry `⟨v, c⟩`, which cancels in the gap but not in the scale: on
    `min ½(x − 10¹⁰)²` over `[10¹⁰ + 1, 10¹⁰ + 2]`, the maximum `x = 10¹⁰ + 2` has gap `2` and
    terms near `2·10¹⁰`, so the `High` tolerance would be about `200` and the maximum would pass.
    Every `Simple` term of §9.4 gives `g*` and the projection onto `dom g*` beside
    its `prox`: in closed form for the norms, the elastic net, boxes, simplices and balls (the
    `ℓ₁` ball by sorting), and through §5.3's projections for the cone indicators, where
    `dom g* = −K*`, `g* = 0` on it, and the gap is `−⟨v, x̄⟩`.

    Centring is not enough when `g*` is not separable: its terms can still be far larger than the
    gap. On the simplex `Δ₃` (`g*(v) = maxᵢ vᵢ`) with `f(x) = (−10⁹ + 0.5)x₁ − 10⁹x₂`, the vertex
    `x̄ = (1, 0, 0)` is not optimal (`(0, 1, 0)` is better by `0.5`), and its gap is `0.5` against
    terms of `10⁹`, which `High` would pass. So for the simplex and the balls, as for the box, the
    gap is written as a sum of nonnegative products, each a distance from `ȳ = x̄ − c` to a face
    times a multiplier, and each product is tested against `ε_abs` plus its own rounding, an
    outward-rounded small multiple of `u_mach` times the product with each difference in it replaced
    by the largest magnitude of the two terms it subtracts, as for the box below. On `Δ₃` that is
    `yᵢ · max(|maxⱼ vⱼ|, |vᵢ|)`, about `10⁹`, not the factors `1` and `0.5` themselves:
    -  simplex `{y ≥ 0, Σyᵢ = R}`: `Σᵢ yᵢ (maxⱼ vⱼ − vᵢ)` (above, `0.5` against `≈ 2·10⁻⁷`,
      rejected);
    - `ℓ∞` ball of radius `R`: `Σᵢ |vᵢ| (R − sgn(vᵢ) yᵢ)`;
    - `ℓ₁` ball: `(R − ‖y‖₁)‖v‖∞ + Σᵢ |yᵢ| (‖v‖∞ − sgn(yᵢ) vᵢ)`;
    - `ℓ₂` ball: `(R − ‖y‖₂)‖v‖₂ + (‖v‖₂‖y‖₂ − ⟨v, y⟩)`, the radial and the angular parts. On the
      ball of radius `10¹⁰` with `f = −x₁`, the point at angle `10⁻⁴` from the minimizer has angular
      part `50`, against `≈ 2·10⁻⁶`, and is rejected.

    Each identity holds for `y` in the set, which the primal test has already measured; the
    products are evaluated at `ȳ`, the projection, so they are nonnegative in exact arithmetic.

    The claim the gap makes is `v ∈ ∂_η g(x̄)` with `η` the tolerance, the `η`-subdifferential: no
    point decreases the linearization `f(x̄) + ⟨∇f(x̄), y − x̄⟩ + g(y)` by more than `η`. It is in
    the objective's units, like §6.6's gap, and not a bound on the stationarity residual: where `g`
    is curved (the `ℓ₂` ball, the elastic net's `½λ₂‖x‖²`), the gap is quadratic in the distance
    from `v` to `∂g(x̄)`, so on `minimize −x + ½x²` the point `x = 1.0001`, with residual `10⁻⁴`,
    has gap `5·10⁻⁹` and passes `High`. The objective there is within `5·10⁻⁹` of the minimum, which
    is what `FirstOrder` reports for `f + g`. The residual itself is not tested, for the reason
    below.

  The distance `dist(w, ∂g(x̄))` is not used. `∂g` jumps at every bound and kink: on
  `min_{x∈[0,10]} 0.5x`, the point `x = 10⁻¹⁶` has `∂g = N_{[0,10]}(x) = {0}` and distance `0.5`,
  and on `min ½(x − 0.5)² + |x|`, `x = 10⁻¹⁵` has `∂g = {1}` and distance `0.5`, though both are
  within rounding of the minimizer. The gap is continuous up to the boundary: `5·10⁻¹⁷` and
  `5·10⁻¹⁶` there. For a box `g` the two tests are the bound KKT conditions of the item above, with
  `λₗ = max(0, ∇f(x̄))` on the lower bounds and `λᵤ = max(0, −∇f(x̄))` on the upper ones as the
  bound multipliers, and the gap their complementarity `Σ (x̄ᵢ − lᵢ)λₗᵢ + (uᵢ − x̄ᵢ)λᵤᵢ`. Each
  product is tested against `ε_abs` plus the rounding of its difference, an outward-rounded small
  multiple of `u_mach · max(|x̄ᵢ|, |lᵢ|) · λₗᵢ` (and likewise with `uᵢ`), never against
  `ε_rel · |lᵢ| · λₗᵢ`, which would grow with the offset of the bound. The
  proximal-gradient residual `‖x − prox_g(x − ∇f(x))‖∞` is not used either. It is in the units of
  `x` and stops growing at the edge of `dom g`, while `‖∇f(x)‖∞` does not. For `f(x) = 10⁹x` and `g`
  the indicator of `[0, 10]`, the maximum `x = 10` has residual `10`, which equals `10⁻⁸·‖∇f‖∞`, so
  that test would certify a maximum at `High`. The test here rejects it: the gap is
  `(10 − 0)·10⁹ = 10¹⁰`, as large as its largest term.
- **`SecondOrder`** adds the sufficient second-order condition: the Hessian of the Lagrangian is
  positive definite on the null space of `J_A`, the Jacobian of the equalities and of the
  **strongly active** inequalities, those with `|cᵢ(x)|` and `|λᵢ|` both past the preset's tests
  (residual within tolerance, multiplier above it). The verifier finds the inertia of
  `K_A = [[∇²L, J_Aᵀ], [J_A, 0]]` with the pivoting factorization of §4.3 (D28), sparse or dense,
  and requires it to be exactly `(n, m_A, 0)`: `n` positive, `m_A` negative, none zero. That holds
  exactly when `J_A` has full row rank and the reduced Hessian is positive definite. It adds no
  regularization, which would change the inertia it is measuring.
  - **Weakly active** inequalities (`cᵢ ≈ 0`, `λᵢ ≈ 0`) are not put in `J_A`, and a point that has
    one is reported `FirstOrder`. Restricting the curvature to `J_A d = 0` with such a row in
    `J_A` would ignore the directions `d` that move into the feasible side, which the critical
    cone keeps: on `min_{x ≥ 0} −½x²` at `(x, λ) = (0, 0)`, the global maximum on `x ≥ 0`, the
    row `x ≥ 0` in `J_A` gives `K_A = [[−1, 1], [1, 0]]`, inertia `(1, 1, 0)`, which would pass.
  - Counting only negative pivots is not enough. A zero or rank-deficient direction shows as a
    zero (or rounding-sized) pivot. Duplicate active rows, as in `min −x₁² + x₂²` subject to
    `x₂ = 0` and `2x₂ = 0`, give inertia `(1, 2, 1)`: two negative pivots, `m_A`, and still a
    maximum along `x₁`. A pivot below the factorization's backward-error bound counts as zero.

  It reports second order only when this check passes. It needs the Hessian, so `Order` is
  `FirstOrder` for problems without one.
- **`Critical`** is the claim of the convex–concave procedure (§14.7): the point is feasible, and it
  is optimal for the convex subproblem linearized at itself. `Nesterov.Verify` imports no solver
  (§2.6 rule 4), so it does not re-solve that subproblem. The claim carries the subproblem in (P)'s
  form with its primal and dual points, and the verifier does not trust it to be the right
  subproblem, nor the parameter map behind it: the claim carries no map. The verifier rebuilds the
  map from the model itself through `Nesterov.Expr.Param` (§12.7), which is not a solver, presolve
  or scaling module, so rule 4 of §2.6 allows the import; the convex parts `f₀, fᵢ` in it are then
  the model's by construction. It computes `αᵢ, γᵢ` from the subtracted parts' values and
  subgradients at the point, through §14.3, takes the penalty weight `τ_k` from the claim, which
  carries it as a scalar and which the verifier requires to be positive, applies the rebuilt map
  to them, and requires the
  claim's `(P)` to equal the result exactly, which `compile`'s determinism (§12.7) makes
  meaningful. The point the claim reports is therefore the
  linearization point `x_k` of the final subproblem, not that subproblem's solution, which differs
  from `x_k` by up to the tolerance and would rebuild a different `(P)`. It then checks, at the
  accuracy preset: the
  claim's primal point restricted to the model's variable columns is the point itself to the
  tolerance; every penalty slack of [Lipp16] is zero; the point is feasible for the original
  constraints, through §14.3 for those whose graph holds no conic-only leaf (§14.10) and, for each
  constraint that holds one, as `b − Ax ∈ K` on those rows of the rebuilt subproblem with `x` made
  of the point in the model's variable columns, zero in the penalty slacks and the claim's values
  in the auxiliary columns, not as the claim's own primal residual, which is measured at its
  solution and not at the point (the routing is by the leaves, not the constraint's shape: a scalar
  `(<=~)` constraint with `lambdaMax` or `sumLargest` on its convex side is scalar, but §14.3
  cannot evaluate it, so it takes the cone test); and the subproblem's primal–dual pair passes
  §6.6's conic KKT tests. Any `τ_k > 0` will do: with the slacks zero, the subproblem's KKT
  conditions, whose slack multipliers lie in `[0, τ_k]`, are those of the linearized problem without
  slacks, so the point is critical for the original.
- **`LocallyInfeasible`** is not a proof. It is a point where the constraint violation is positive
  and stationary, which is what a restoration phase that fails can show. Its name says so, and it
  carries the violation and its stationarity measure.
- **`BelowLimit`** replaces "unbounded": a verified feasible point whose minimized objective `f` is
  below a limit (default `−10²⁰`, Ipopt's convention).
- **`BestFound`** reports the best observed point: for noisy problems, the observed point with the
  best posterior mean, with that mean and its standard deviation. The constraint values are as
  observed. Nothing is claimed about optimality.

There are no conversions between these types. A user who knows the problem is convex can solve it
through the convex core (D25) and get an `Outcome`.

### 14.5 Robustness for nonlinear problems

The layer of §6, adapted:

- **Analysis** (§6.1) adds interval evaluation of the objective and constraints over the variable
  bounds. It warns about atoms whose domain is not implied by the bounds, boxes that reach a pole of
  an atom, where interval bounds are infinite (§14.8), ranges of derivative magnitudes at the start
  point, nonsmooth atoms and unbounded variables in nonconvex terms.
- **Presolve** applies §6.2's reductions to linear rows and to variables that appear only linearly.
  Nonlinear rows are kept as they are, except for bound tightening, which the global solver uses
  (§14.8).
- **Scaling** uses gradients at the start point: the objective and each row are scaled so that their
  largest gradient entries are at most a set value, as [Ipopt] does. Factors are rounded to powers
  of two (§6.4).
- **One termination definition and one verifier**, in the original space (§14.4), with the presets
  of D14.
- **Set-backs** (§6.7) add: an inertia correction, an increase of the regularization, a failed trial
  point outside an atom's domain, an entry into restoration, and a filter that rejects every trial
  point. The fallback chain for NLP is the interior-point method, then the same with an exact
  Hessian replaced by L-BFGS or the reverse, then SQP from the best iterate when the problem is
  small.

### 14.6 Local solvers

**Trust region** (added to §9.2): Steihaug–CG for large or matrix-free problems [Steihaug83];
Moré–Sorensen with the eigendecomposition of §4.4 for small dense ones [MoreSorensen83]; bounds by a
projected step [ConnGouldToint]. It is the default when a Hessian or Hessian–vector product exists
and convexity is not known. Newton with a modified Cholesky factorization stays for convex `f`.

**Nonlinear least squares.** The form is residuals `r(x)` with Jacobian `J`, minimizing
`½ Σ ρ(rᵢ²)` with `ρ` the identity or a robust loss (Huber, Cauchy, soft-ℓ₁, arctan).

- Levenberg–Marquardt as a trust-region method with Moré's scaling [More78]. The step solves the
  augmented least-squares system by the normal equations or the quasidefinite augmented system of
  §10.3 (dense QR when `J` is small and dense), chosen by symbolic cost, or by LSMR on `J` as an
  operator when the predicted factorization exceeds the memory budget. `Residuals` always gives `J`
  as a sparse `Pattern` and values (§14.2); it has no matrix-free form, and one waits for a user who
  needs it.
- Geodesic acceleration [Transtrum12] as an option, for narrow curved valleys.
- Robust losses scale each residual and its Jacobian row so that the step stays a least-squares
  step. The rule is Ceres's corrector. Where `ρ''(s) > 0`, the correction of [Triggs00] applies,
  with the square-root factor `1 + 2sρ''(s)/ρ'(s)`. Where `ρ''(s) ≤ 0`, the curvature term is
  dropped and the scaling is `√ρ'(s)` alone, which is iteratively reweighted least squares. The
  test is the sign of `ρ''`, not of the factor, which is negative for Cauchy at `s > 1` and arctan
  at `s > 1/√3`. All four built-in losses are concave in `s = r²` (Huber has `ρ'' = 0` up to `δ²`
  and `ρ'' < 0` beyond it), so **they always take the `√ρ'` branch, and [Triggs00]'s correction
  runs only for a user's loss with `ρ'' > 0`**. That is deliberate. The alternative, SciPy's,
  clamps the factor at a small positive `ε` and uses the curvature term wherever the factor is
  positive. It was not chosen because, where the factor is clamped, the residual is divided by
  `√ε` and magnified, while Ceres's rule never scales a residual by more than `√ρ'`. M16.6 compares
  the two on problems with outliers and records the result.
- Bounds by a projected trust-region step.
- The nonlinear models (§14.11) recognize a sum of squared expressions, so a user does not choose
  this form by hand.

**Interior-point NLP** [Ipopt]. Inequality rows get slacks and the problem becomes a sequence of
barrier problems. Each iteration solves the primal-dual system

```
[ W + Σ + δ_w I        Jᵀ     ] [Δx]   [r₁]
[      J            −δ_c I    ] [Δλ] = [r₂]
```

with the symmetric indefinite LDLᵀ with pivoting of §4.3 (D28), which reports the exact inertia. `W`
is the Hessian of the Lagrangian, or its L-BFGS approximation. The inertia must be `(n, m, 0)`: with
too few positive eigenvalues `δ_w` grows by [Ipopt]'s rule, and with zero eigenvalues `δ_c` is used,
as for a rank-deficient `J`. The factorization without pivoting (inertia mode) would need `W + Σ +
δ_w I` positive definite on all of `ℝⁿ`, which keeps `δ_w` away from zero at a solution where the
curvature is negative off the null space of `J`, and loses superlinear convergence there. Other
components:

- the fraction-to-the-boundary rule;
- a filter line search with second-order corrections [FletcherLeyffer02];
- a restoration phase that minimizes the ℓ₁ constraint violation, itself a smaller NLP of the same
  kind, and gives `LocallyInfeasible` when it ends at a stationary point;
- the monotone barrier update by default, and the adaptive update of [NWW09] as an option;
- warm starts from a primal-dual point with a shifted barrier.

The KKT matrix shares its pattern across iterations, so the symbolic analysis of §4.2 runs once.

**SQP** [SNOPT]: an active-set method for small problems and sequences of related problems (model
predictive control). QP subproblems are solved by the dual active set (§10.1), which needs a
positive definite Hessian. A damped BFGS approximation keeps it so. An ℓ₁ merit function or a filter
decides acceptance. Its warm start from the previous active set is why it exists alongside the
interior-point method.

**Multistart** [RinnooyKanTimmer87]: start points from a scrambled Sobol sequence [JoeKuo08] over
the bounds, seeded (D21). Starts are clustered so that local solves are not repeated from points
near a minimum already found. The result is the best `LocalOutcome`, with the distinct local optima
in the report. Its claim stays local. Multistart drives local solvers and builds outcomes through
`Nesterov.Verify`, so it is not a solver: it is `Nesterov.Frontend.Multistart`, which rule 3 of §2.6
lets import the local solvers, and which rule 2 does not bar from `LocalOutcome` and `Report`. It is
reached through `NLSettings`' `starts` (default `1`, no multistart): rules 4–7 of §14.10,
`minimizeLocal` and `minimizeLsq` run it when `starts > 1`, and the plan says so. The sequence needs
a finite box, so `starts > 1` with a variable that has an infinite bound is `Refused` (§14.4) with a
`SetupError` naming the variable, never a start at `±∞` or `NaN`.

### 14.7 Sequential convex methods and several objectives

**The convex–concave procedure** [Lipp16, ShenDCCP]. A problem

```
minimize f₀(x) − g₀(x)   subject to   fᵢ(x) − gᵢ(x) ≤ 0
```

with every `fᵢ` and `gᵢ` convex is solved by replacing each `gᵢ` by its linearization at the current
point and solving the convex problem that results. With a penalty on slack variables whose weight
grows, the start point need not be feasible [Lipp16]. In the typed language each `gᵢ` is an `Expr m
Identity 'Convex g` (§12), so the split is checked when the program is compiled (§15.13). The
linearization `gᵢ(x_k) + ∇gᵢ(x_k)ᵀ(x − x_k)` is written `αᵢ + γᵢᵀx` with two parameters per
`gᵢ`, the gradient `γᵢ = ∇gᵢ(x_k)` and the intercept `αᵢ = gᵢ(x_k) − γᵢᵀx_k`, both computed
outside the model at each iterate. Taking `x_k` and `∇gᵢ(x_k)` themselves as the parameters
would not do: `gᵢ(x_k)` is not affine in `x_k`, and `∇gᵢ(x_k)ᵀx_k` is a product of two
parameters, which `compile` rejects with `NotDpp` (§12.7). In `αᵢ + γᵢᵀx` each parameter enters
once, as a constant or as the coefficient of a variable, so the subproblem is compiled once
through `Nesterov.Expr.Param` (§12.7, D27) and re-solved through a session. The penalty variant's
weight `τ_k`, the coefficient of the slacks in the objective, grows from one iterate to the next
(`τ_{k+1} = min(τ_max, μτ_k)` [Lipp16]), so it is a third parameter, a `'NonNeg` scalar, which
also enters once, as the coefficient of the slack sum.

Gradients of convex atoms come from §14.3. The conic-only constructs of §14.10 (`psdVar`, `(≽)`,
the matrix atoms) have no derivatives there, so the subtracted parts `gᵢ` may not hold them:
`(<=~)` and `minimizeDiff` record conic-only leaves as §14.10's graph does, and `minimizeDC`
returns `Invalid` with a `ProblemError` naming one on the subtracted side. On the convex side `fᵢ`
they are allowed, since only the subproblem holds that side and the convex core has their cones;
the subproblem keeps such a constraint as a conic row, and the `Critical` check of §14.4 tests
it there instead of through §14.3. The `gᵢ` are linearized before the
subproblem is built, so the subproblem's duals say nothing about them. At a kink, §14.3's derivative
code returns an element of the atom's subdifferential, each atom documenting which, and the chain
rule over a DCP-valid graph composes these into a subgradient of `gᵢ`: a nondecreasing convex outer
function times a subgradient of a convex inner one, or a nonincreasing one times a supergradient of
a concave inner one, is a subgradient of the composition. The result is `LocallyOptimal Critical`
(§14.4).

**Several objectives** [Ehrgott05], by scalarization only (D26):

- **Weighted sums** give the supported Pareto points, one convex solve per weight vector.
- **ε-constraints** give every Pareto point of a convex problem: one objective is minimized with the
  others bounded.
- Both are parametrized models, so a front is a sequence of re-solves.
- Each point is a verified `Outcome`. A filter marks dominated points, and the front reports the
  weights or bounds that produced each point and its objective vector (§14.11).

### 14.8 Global optimization

Spatial branch and bound over factorable problems, in §13's search (one `step` per node,
deterministic, `MixedOutcome`). Integer variables are handled as in §13, so MINLP needs no second
search.

- **Bounds are required** on every variable that occurs in a nonconvex term. Where none are given,
  bound tightening must derive them. Otherwise, or when an atom has no interval extension on this
  platform (§14.3), the problem is reported as unsuitable for a global solve, as
  `unsolved (Unsupported reason)` (§5.4, §13.3), and a local solve is offered in the plan. A
  variable that occurs only linearly or in convex terms needs no bound and may stay unbounded: the
  epigraph variable of an `.nl` model's `minimize objvar` subject to `f(x) − objvar ≤ 0`, or an
  `x ≥ 0` in a convex part. Bound tightening usually bounds `objvar` from below by interval
  evaluation of `f` and from above by the incumbent, and the rules below say what happens when it
  does not.
- **Relaxations.** Each node's relaxation is a convex problem in (P)'s form. The analysis of
  §14.3 classifies every subexpression by its convexity on the node's box:
  - Convex subexpressions are canonicalized exactly, by `Nesterov.Expr.Canon` (§12.6, D27).
  - Bilinear terms and compositions get McCormick envelopes [McCormick76].
  - Univariate atoms get secants and tangents on the box.
  - Remaining twice-differentiable terms get αBB underestimators, with `α` from an interval bound on
    the Hessian [alphaBB].
  - Polyhedral parts are kept polyhedral, so the dual simplex warm-starts at every node
    [TawarmalaniSahinidis05].
- **Outward rounding.** Every coefficient of a relaxation is computed in interval arithmetic
  (§14.3), and its rounded value is chosen on the side that keeps the relaxation valid. A
  relaxation that cuts off a feasible point is the quiet failure of §19.10.
- **Bound tightening**: feasibility-based tightening by forward and backward interval propagation
  through the graph at every node; optimization-based tightening at the root with a work limit;
  tightening from reduced costs against the incumbent [Belotti09].
- **Branching** on a variable that occurs in the term with the largest relaxation error, at a point
  between the relaxation's value and the middle of the box. Reliability pseudo-costs come from §13.5.
- **Safe bounds** (D17). Every variable in a nonconvex term is bounded, and the correction of
  [NeumaierShcherbina04] applies to the relaxation's dual point whenever every variable is, with the
  conic correction and outward rounding of §13.3. That includes the auxiliary variables that
  canonicalization adds for epigraphs: each gets the bounds of the expression it stands for, by
  interval evaluation (§14.3). Interval evaluation can be unbounded on a bounded box, where the box
  reaches a pole of `log`, `1/x` or `tan`. Such a node does not use the free-variable fallback of
  §13.3. Its bound is `−∞`, unless two things are shown by outward-rounded evaluation. First, the
  unbounded variable's entry in the dual residual `r_d` is exactly zero. Second, every cone block
  whose slack involves the variable has `d̄_b = 0`, because an epigraph variable also enters the
  slack `s = b − Ax`, and an unbounded slack makes the penalty `d̄_b · sup ‖s_b‖₂` of §13.3
  infinite. Third, the variable is outside the support `S` of `P`, so the quadratic correction `½ε ·
  max ‖x_S − x̃_S‖₂²` of §13.3 does not reach it; an epigraph variable always is, since
  canonicalization keeps only the quadratic terms of the objective in `P`. When all three hold,
  every term of the correction that multiplies the infinite bound has a factor exactly zero and is
  left out (§13.3). A node with a bound of `−∞` is branched, never pruned, unless the search stops
  on an unbounded relaxation (below). A variable that is unbounded because it occurs only linearly
  or in convex terms, and not because of a pole, is the free variable of §13.3: when the three
  conditions fail for it, as they do whenever `(r_d)ⱼ` is a rounding-sized `10⁻¹⁶` rather than
  `0.0`, the node uses §13.3's fallback, the verified dual objective of a `Solved` relaxation, and
  its bound is `WithinTolerance`. It may be pruned on, as in §13.3, so the search finishes, and the
  outcome's rigour says the bound is not proved. Likewise a node is closed as infeasible only when
  its certificate's interval check of §13.3 succeeds, or when outward-rounded bound tightening
  empties its box, which is a proof by itself and is logged as such; a certificate that passes only
  to `ε_inf` is branched on, not trusted. So every closure is `Safe`, every node bound is `Safe`
  except one from that fallback, and a problem whose optimum is at a pole, such as `min log x` over
  `[0, 1]`, ends with the bound `−∞` rather than an invented one.
- **Minimum width.** Branching toward a pole never closes a node, and the default node and time
  limits are none (§13.6). `GlobalSettings` therefore has a minimum box width, relative to the root
  box's width in each variable (default `10⁻⁹`). Only variables in nonconvex terms are branched on
  for their width, and they are bounded at the root, so the root width is finite; a variable
  unbounded at the root is never a candidate and its width is not computed, so `∞ / ∞` does not
  arise. A variable whose interval is narrower is not branched on. A node with no other candidate
  stays open with its bound, and when only such nodes remain the search stops with `MinimumWidth`
  (§5.4). `min log x` over `[0, 1]` thus ends after about thirty bisections, with an incumbent near
  `0`, the bound `−∞`, `Safe`, and `MinimumWidth`. The width is checked against interval bounds, so
  a stop is never a claim about the optimum.
- **Unbounded relaxations.** A linear or convex variable may be unbounded, so a node's relaxation can
  be `DualInfeasible`, with a ray `d` and the bound `−∞`. Two cases differ:
  - `d` moves a variable of a nonconvex term or an auxiliary variable of one, as at a pole. Branching
    can tighten that term, so the node is branched as above.
  - `d` is zero on all of them: with those entries set to zero, it still passes §6.6's test of a dual
    certificate. Then no branching on a nonconvex term helps. Every row that changes between nodes
    holds only those variables, on which `d` is zero, so `d` is a ray at every node whose relaxation
    is feasible. Nor does branching on an integer variable that `d` moves, since the child on the
    unbounded side keeps the ray.

  In the second case the bound of any node that holds a feasible point is `−∞` for good, and only a
  proof of infeasibility or an incumbent is left to find. If there is an incumbent, the search stops
  at once, with `Feasible`, the bound `−∞` and `UnboundedRelaxation` (§5.4). If there is none, the
  search goes on with a zero objective in the relaxations and in the local solver. It ends with that
  same outcome at its first incumbent, whose value is reported under the original objective, or
  with `Infeasible` when every leaf is closed, or at a limit or `MinimumWidth` with `NoIncumbent`.
  `min −t + sin x` with `t ≥ 0` and `x` in `[0, 1]` thus stops at the root, where bisecting `x` to the
  minimum width would take about `10⁹` nodes. The outcome is not `Unbounded` (§14.4): the ray holds
  to a tolerance, and stopping on it claims nothing, because the bound `−∞` is always true.
- **Incumbents**: the local NLP solver of §14.6 at selected nodes, with integers fixed. The
  heuristics of §13.5 run over the relaxation. Every incumbent is verified in the original space at
  the accuracy preset (§13.3).
- **Shor and moment bounds.** For a QCQP, the Shor relaxation [Shor87], and for a polynomial problem
  of low degree and dimension, the moment relaxation at a chosen level [Lasserre01, Parrilo03],
  solved by the semidefinite interior-point method (§7). Moment relaxations give lower bounds only.
  They are posed on the node's box, which every global problem has (below): the box adds the
  redundant constraint `Σᵢ (xᵢ − lᵢ)(uᵢ − xᵢ) ≥ 0`, which makes the quadratic module Archimedean
  so that the bounds converge [Lasserre01], and it bounds the moment matrix's eigenvalues, which
  [Jansson08] needs. Without a compact domain a relaxation can be useless at every order: Motzkin's
  polynomial is nonnegative but `M − γ` is not a sum of squares for any `γ`, so the unconstrained
  bound is `−∞`. A semidefinite dual objective is a valid bound only after the correction of
  [Jansson08] for the dual's measured violation, given that eigenvalue bound. The corrected bound
  is used at the root and, for small problems, at nodes.
- **Convex MINLP** is solved by outer approximation [Pajarito]. §13.5's master gets gradient cuts
  for convex nonlinear constraints, besides `K*` cuts for conic ones. Convexity is proved by the
  value-level DCP check (`Nesterov.Expr.Convexity`, §12.8) or by interval analysis over the box,
  never assumed. `planNonlinear` sends an integer problem here, rather than to spatial branch and
  bound, when its continuous relaxation is proved convex (§14.10); its variables need no bounds,
  and the node bounds follow §13.3, `WithinTolerance` for free variables as there.

### 14.9 Black-box methods (`nesterov-blackbox`)

**Ask and tell** (D22):

```haskell
setup :: BBSettings -> BlackBox -> ST s (Either SetupError (Optimizer s))
ask   :: Optimizer s -> Int -> ST s [Point]                    -- up to q points to evaluate
tell  :: Optimizer s -> [(Point, Observation)] -> ST s ()
best  :: Optimizer s -> ST s (Maybe Evaluated)

data Observation = Observed Double (Vector Double) (Maybe Double)  -- value, constraints, noise sd
                 | Failed                                          -- the evaluation did not complete
```

```haskell
minimizeBB   :: BBSettings -> BlackBox -> (Point -> Observation)
             -> Either SetupError (Result BlackBoxOutcome)
minimizeBBIO :: BBSettings -> Hooks -> Int -> BlackBox -> (Point -> IO Observation)
             -> IO (Either SetupError (Result BlackBoxOutcome))    -- the Int: concurrency limit
```

- The pure driver `minimizeBB` takes `Point -> Observation`.
- The `IO` driver `minimizeBBIO` takes `Point -> IO Observation`, a concurrency limit, and §1.4's
  deadline, cancel and log hooks. It evaluates a batch with `async`.
- Both return `Result BlackBoxOutcome` (§5.4), or the `SetupError` of `setup` when the space or
  settings are invalid, as `withSession` does (§11.4). Set-backs and fallbacks go to the `Report`,
  beside the outcome. `NoneFound` is the outcome when every evaluation returned `Failed`, or a
  deadline or cancellation came before the first observation; nothing is invented to fill
  `BestFound` (D19). `Observed` is `Observation`'s constructor; `Evaluated` is what `best` keeps of
  one, with the point it was taken at.
- A run is resumed by replaying its history into `tell`. Given the seed (D21), this reproduces the
  state exactly, so no workspace needs to be serialized.
- A `Failed` evaluation is recorded as an infeasible point. Bayesian optimization models failures as
  a constraint.

**Methods for cheap evaluations:**

- **Nelder–Mead** with dimension-adaptive parameters [GaoHan12] and restarts.
- **BOBYQA** [Powell09] for bound constraints and **COBYLA** [Powell94] for general black-box
  constraints: model-based trust regions [ConnScheinbergVicente].
- **CMA-ES** with IPOP and BIPOP restarts [Hansen16]: the default for rugged or multimodal
  functions. Its covariance update uses the dense eigendecomposition of §4.4.
- **Differential evolution** [StornPrice97] with self-adaptive parameters, for mixed and
  categorical spaces at large budgets.

**Bayesian optimization**, for expensive or noisy evaluations:

- **Surrogate.** A Gaussian process [RasmussenWilliams]: Matérn-5/2 kernel with per-dimension
  lengthscales, inputs mapped to the unit cube, outputs standardized. Hyperparameters are fitted by
  maximizing the marginal likelihood with the lengthscale priors of [Hvarfner24], using L-BFGS-B
  (§9.2) from several starts. The posterior uses the dense Cholesky of §4.4, with jitter that grows
  on failure (a set-back).
- **Noise**: none, a known variance per observation, or a learned homoscedastic variance.
- **Acquisition**: log expected improvement [Ament23] by default; log noisy expected improvement with
  noise; upper confidence bound [Srinivas10] and probability of improvement as options. Constraints
  multiply the probability of feasibility under their own GPs.
- **Batches**: `q > 1` points by Monte Carlo acquisition over fixed quasi-random base samples
  [BoTorch]. The samples are fixed, so the acquisition is a deterministic, differentiable function
  and the run is reproducible.
- **Acquisition optimization**: L-BFGS-B from the best of a Sobol set of raw candidates. Gradients of
  the acquisition are written by hand and tested against finite differences.
- **Initial design**: a scrambled Sobol set of size `2d + 2` unless the user supplies points.
- **Integer and categorical inputs**: rounding inside the kernel's input transform, and an optimizer
  that alternates between continuous and discrete coordinates.
- **Higher dimensions**: TuRBO's trust region around the incumbent [TuRBO], as an option.
- **Size**: exact GPs up to a few thousand observations. Sparse GPs are D-deferred-14.
- **Robustness**: `ask` always returns points. If the GP cannot be fitted, the method falls back to
  the previous hyperparameters, then to the next Sobol point. If the acquisition optimizer fails, it
  takes the best raw candidate. Each fallback is a set-back in the report.

**Selection.** `planBB` chooses from the budget per dimension, whether the evaluation is declared
noisy or expensive, and the constraints. Expensive or noisy: Bayesian optimization. Cheap and
smooth, with bounds: BOBYQA. With black-box constraints: COBYLA. Cheap and rugged: CMA-ES. Mixed or
categorical at large budgets: differential evolution. The rules are data, with reasons, as in §11.3.

### 14.10 The front end

```haskell
data NLOutcome = Convex Outcome | Local LocalOutcome | Global MixedOutcome   -- by the rule that ran

solveNonlinear :: NLSettings -> NonlinearProblem -> Result NLOutcome
solveGlobal    :: GlobalSettings -> NonlinearProblem -> Result MixedOutcome
minimizeLocal  :: NLSettings -> Nonlinear -> Vector Double -> Result LocalOutcome
minimizeLsq    :: NLSettings -> Residuals -> Vector Double -> Result LocalOutcome   -- §14.6
```

`minimizeLsq` is the entry point for residuals given directly, as the bundle-adjustment and
curve-fitting benchmarks do; rule 4 below compiles a graph's sum of squares to the same form.

`planNonlinear` is pure and total, like `plan` (§11.3), with reasons. As in §11.3, integer
variables select a global search before any rule below, because a local solver cannot handle them:
outer approximation (§14.8; `Global`) when the continuous relaxation is proved convex by the
value-level DCP check or by interval analysis over the box, and spatial branch and bound (§14.8;
`Global`) otherwise. A solver the user named is then the solver for incumbents and for the
node relaxations it can take, never the solver of the whole problem, and the plan's reason says so.
Rules, first match first:

| # | If | Then | Because |
| :--- | :--- | :--- | :--- |
| 1 | The user named a solver | that solver | §11.3 rule 1 |
| 2 | The graph passes the DCP check (`Nesterov.Expr.Convexity.check`, §12.8, D27) | canonicalize and solve with the convex core; `Convex`, the objective's constant in `offset` and a maximization in `sense` (§5.1), so its values are those `Local` would report | A convex claim is stronger (D25) |
| 3 | A global solve requested | spatial branch and bound (§14.8); `Global` | |
| 4 | A sum of squared expressions, no constraints beyond bounds | nonlinear least squares | |
| 5 | No constraints beyond bounds | trust region, or L-BFGS-B without second derivatives | |
| 6 | Small, with a warm start | SQP | |
| 7 | Otherwise | interior-point NLP | The default for NLP |

Rules 4–7 give `Local`. `NLOutcome` keeps the three grades apart (D19, §15.12): it is a sum, with no
function that turns one into another.

**Conic-only constructs.** `liftDCP` and `fromDCP` admit all of §12, including `psdVar`, `(≽)` and
the matrix atoms (`lambdaMax`, `lambdaMin`, `nuclearNorm`, `sigmaMax`, `logDet`, `matrixFrac`,
`sumLargest`). Rule 2 handles them, since the convex core has their cones. Past rule 2 they have
nowhere to go: `Nonlinear` has scalar rows `l ≤ c(x) ≤ u` only, §14.3 gives these atoms no
evaluation with derivatives and no interval extension, and the global solver's incumbents come
from the local solver (§14.8). The graph records which leaves are conic-only, and a graph that
holds one is not compiled to `Nonlinear` and not given to a global search, whatever route would take
it there: failing rule 2, having integer variables (which select outer approximation or spatial
branch and bound before rule 2 is tried), or being passed to `solveGlobal` or `solveGlobalM`, which
skip the rules. The plan, or `solveGlobal`'s own check, is `Unsupported` with a reason naming the
construct and the constraint (§5.4). Rule 1 does not get around this: a solver the user names that
is not a convex-core solver gets the same `Unsupported` for such a graph, and a named convex-core
solver is used only if the graph passes rule 2's check. `solveNonlinear` reports it as
`Global (unsolved reason)` (§13.3), the outcome that claims nothing (`NoIncumbent` with the `Safe`
bound `−∞`), because `LocalOutcome` has no constructor without a point and `Stopped` would need a
`BestIterate` that was never computed. A user who needs one in a nonconvex model writes it in a
smooth form (an eigenvalue bound as a scalar constraint, say) or keeps the model DCP. A DCP-valid
graph with integer variables goes to §14.8's outer approximation. One that also holds a conic-only
leaf could go to §13's mixed-integer conic search instead of being `Unsupported`; that refinement is
not planned.

A start point is required for rules 4–7 when no bounds give one. Otherwise the projection of zero
onto the bounds is used, and the analysis warns.

### 14.11 In the modelling language

`Nesterov.Model.Nonlinear` in `nesterov-model`:

```haskell
newtype NExpr m (f :: Type -> Type)        -- the same term, with no curvature or sign index

instance Num (NExpr m Identity); instance Fractional (NExpr m Identity); instance Floating (NExpr m Identity)

nlVariable  :: (Shape f) => Bounds f -> NModel m (NExpr m f)
intVariable :: (Shape f) => Bounds f -> NModel m (NExpr m f)
(<=.), (==.) :: NExpr m f -> NExpr m f -> NModel m (Multiplier m f)
liftDCP     :: Model m a -> NModel m a                         -- DCP variables and constraints
fromDCP     :: Expr m f c g -> NExpr m f                       -- a convex expression, kept exact
unpackN     :: (Shape f) => NExpr m f -> f (NExpr m Identity)  -- components, as §12.5's unpack
packN       :: (Shape f) => f (NExpr m Identity) -> NExpr m f  -- its inverse
startAtN    :: NExpr m f -> f Double -> NModel m ()            -- a variable's x₀

data NObjective m
minimizeN, maximizeN :: NExpr m Identity -> NObjective m

nvalue       :: NExpr m f -> Query d m (f Double)
multiplier   :: Multiplier m f -> Query d m (Maybe (f Double))   -- Nothing under a global outcome
asMultiplier :: Dual m f -> Multiplier m f                       -- a lifted DCP constraint's dual

solveNL      :: NLSettings     -> (forall m. NModel m (NObjective m, Query 'NoDuals m a))
             -> Result (NLModelOutcome a)
solveGlobalM :: GlobalSettings -> (forall m. NModel m (NObjective m, Query 'NoDuals m a))
             -> Result (MixedModelOutcome a)
```

- **`linear`'s own operators work here.** D10's reason for re-exporting them does not apply:
  without curvature indices, `NExpr m Identity` is a lawful `Num`. So `V3 (NExpr m Identity)` takes
  `^+^`, `dot` and `!*` from `linear` directly. `NExpr m V3` and `V3 (NExpr m Identity)` are
  different types: a variable is made as the first, `unpackN` gives the second for arithmetic, and
  `packN` turns a result back into the first for `(<=.)`, `(==.)` and `nvalue`. Both are
  `Shape`-indexed, so neither can change a shape.
- **Start points.** `startAtN` gives a variable its `x₀`, as `startAt` does for `DCModel`, and
  fills the start point that §14.10 requires for rules 4–7 when no bounds give one. Variables
  without one start at the projection of zero onto their bounds (§14.10), which for [COPS]'s models
  can be a singular or symmetric point. On an expression that is not a variable, a second time
  for one variable, or with a value that is not finite, it makes the model `Invalid`, and so does
  `startAt` in a `DCModel`.
- **Objectives.** `minimizeN` and `maximizeN` take any scalar `NExpr`, with no curvature
  condition; `NObjective m` is to `NModel` what `Objective m` is to `Model`.
- **`fromDCP`** lets a model state that a part is convex. The global solver then relaxes only the
  rest. Its argument is built from variables made in the same model by `liftDCP` (`liftDCP
  variable`), which share the model tag `m`, so a DCP part and a nonlinear part can use the same
  variables.
- **Multipliers.** A global or mixed-integer outcome has no multipliers (§15.11), so `multiplier`
  returns `Nothing` under one, and `Just` under `Solved` and `LocallyOptimal`. The same model can
  therefore be given to `solveNL` and to `solveGlobalM`. Both take `Query 'NoDuals` (§12.6), so a
  `Dual` from a constraint lifted by `liftDCP` is read through `asMultiplier` and `multiplier`,
  which answers `Just` when rule 2 of §14.10 solved the model in the convex core.
- **The DC interface** of §14.7 is `Nesterov.DCP.DC`, with its own model monad, as `MixedModel`
  and `NModel` have:

  ```haskell
  newtype DCModel m a                                   -- a Model plus difference-of-convex parts
  liftDC     :: Model m a -> DCModel m a
  (<=~)      :: (IsConvex c₁, IsConvex c₂)
             => Expr m f c₁ g₁ -> Expr m f c₂ g₂ -> DCModel m ()       -- f − g ≤ 0, entrywise
  startAt    :: Expr m f 'Affine g -> f Double -> DCModel m ()          -- a variable's x₀
  data DCObjective m                                                    -- f₀ − g₀
  minimizeDiff :: (IsConvex c₁, IsConvex c₂)
               => Expr m Identity c₁ g₁ -> Expr m Identity c₂ g₂ -> DCObjective m
  minimizeDC :: DCSettings
             -> (forall m. DCModel m (DCObjective m, Query 'NoDuals m a))
             -> Result (DCModelOutcome a)
  ```

  Both parts take any curvature that `IsConvex` admits, `'Constant` and `'Affine` included, as
  `(<=.)` and `minimize` do (§12.6). The examples of [ShenDCCP] and [Lipp16] need this: circle
  packing's constraint `2r ≤ ‖cᵢ − cⱼ‖₂`, written `<=~` with `norm (cᵢ ^-^ cⱼ)` on the right, has
  an affine left side, and its objective, maximizing `r`, has an affine first part and a constant
  second one. Boolean least squares' `xᵢ² = 1` and phase retrieval's `|aₖᵀx|² = yₖ` are each two
  `(<=~)` constraints with a constant on one side. `DCObjective m` hides the
  curvature and sign indices of the two parts, as `Objective m` does, so the type of `minimizeDC`'s
  argument does not depend on them.

  `(<=~)` is an action of `DCModel`, not of `Model`, so a difference-of-convex constraint cannot
  reach `solveModel` or `compile`, and a program that uses one where a convex one is required does
  not compile (§15.8, §15.13, D19). Both sides are convex expressions (§15.13). `minimizeDC` takes
  `Query 'NoDuals`, because the subproblem's duals say nothing about the linearized parts (§14.7).
  `DCModelOutcome a` has the shape of `LocalOutcome` (§14.4), with `a` under `LocallyOptimal` and
  `BelowLimit`, plus `Invalid ProblemError` as `ModelOutcome` has. The procedure starts from the
  values given by `startAt`; a variable with none starts at a point drawn from `DCSettings`' seed
  (D21), not at zero, because at `x₀ = 0` a symmetric concave term such as `−‖x‖₂` in circle
  packing has the zero subgradient and the procedure stalls at its first step.
- **Several objectives** are `paretoWeighted` and `paretoEpsilon`. Each point is a convex solve,
  so they take `Query 'WithDuals`:

  ```haskell
  paretoWeighted :: Settings -> [Vector Double]           -- weight vectors, each nonnegative
                 -> (forall m. Model m ([Objective m], Query 'WithDuals m a))
                 -> Either CompileError [ParetoPoint a]
  paretoEpsilon  :: Settings -> Int -> [Vector Double]    -- index from 0; the k − 1 others' bounds
                 -> (forall m. Model m ([Objective m], Query 'WithDuals m a))
                 -> Either CompileError [ParetoPoint a]

  data ParetoPoint a = ParetoPoint
    { scalarization :: Vector Double             -- the weights or the bounds that produced it
    , objectives    :: Maybe (Vector Double)     -- (f₁(x), …, fₖ(x)) in their senses; if Solved
    , outcome       :: Either ParamError (Result (ModelOutcome a))
    , dominated     :: Bool
    }
  ```

  The model is compiled once (§12.7), with the weights or bounds as its parameters, and each vector
  is a `resolveWith`; a `CompileError` (`NotDpp` among them) is returned before any solve. Each
  `Objective` keeps its sense: a `maximize` term enters a weighted sum negated and an ε-constraint
  as `fᵢ ≥ εᵢ`, so a weight is always nonnegative and a bound always a floor or a ceiling in the
  objective's own direction. For `k` objectives a weight vector has length `k`, and a bound vector
  length `k − 1`: the bounds of the other objectives in the order of the list, with the chosen one
  left out. A weight or bound vector of the wrong length (`WrongLength`), a negative weight, or a
  weight or bound that is not finite is a `ParamError` in that point's `outcome`. `paretoEpsilon`'s
  index chooses the objective the model is compiled with, so one out of range is the `CompileError`
  `NoSuchObjective`, and there are no points. An empty list of objectives is `NoObjectives` from
  both functions, checked before the index. `objectives` is evaluated from the verified point, since
  `Solution` holds only the scalarized value, and the dominance filter compares those vectors across
  points, marking rather than dropping, so every input vector has its point.
- `NLModelOutcome a` has the shape of `NLOutcome`: `ModelOutcome a`, a local outcome, or
  `MixedModelOutcome a`, according to the rule of §14.10 that ran, plus its own
  `Invalid ProblemError` for a model that fails before any rule runs, such as a bad `startAtN`.
  A model with `intVariable` goes to a global search, outer approximation or spatial branch and
  bound (§14.10). `a` exists under `Solved`,
  `LocallyOptimal`, `Optimal`, `Feasible`
  and `Unbounded`, and nowhere else.

### 14.12 Testing and benchmarks

- **Derivatives:**
  - Gradients, Jacobians and Hessians of random graphs agree with exact rational evaluation where
    every atom is rational, and with finite differences elsewhere.
  - Hessians are symmetric.
  - Computed patterns contain every nonzero.
  - The coloring compresses without loss, checked by recovery of the dense matrix.
- **Intervals:** for random graphs and boxes, the interval evaluation contains the function's value
  at every sampled point, computed in exact arithmetic where possible.
- **The verifier**, as in §16.2: hand-built KKT points, points that miss each condition by just more
  than the tolerance, and a saddle point that passes first order and fails second order.
- **Convex agreement:** every convex problem in the corpus (§16.3) solved by the NLP solver reaches
  the convex core's objective, to tolerance. This is the differential test of §16.3 extended across
  the boundary between the convex and nonconvex solvers.
- **Global:**
  - Brute force for box-constrained nonconvex QPs of up to eight variables: enumerating the active
    sets of the KKT system gives the exact global optimum.
  - Each relaxation is valid: its value never exceeds the objective at sampled feasible points of
    the box.
  - Node counts are goldens.
- **Black box:**
  - CI checks determinism, with exact goldens of evaluated points for fixed seeds.
  - Gaussian-process posteriors against a dense closed form; likelihood and acquisition gradients
    against finite differences.
  - Quality over many seeds is measured nightly, never gated in CI (§19.11).
- **Sets** (fetched and pinned as in §17.2), with references (§17.4):

| Set | Class | Reference |
| :--- | :--- | :--- |
| [MGH81] | unconstrained, least squares | SciPy, Ceres optional |
| [NISTStRD] nonlinear regression, both starting points | least squares | MINPACK through SciPy |
| Bundle adjustment in the large [BAL]: the Ladybug, Trafalgar, Dubrovnik and Venice problems, read by a loader in `nesterov-bench` | sparse least squares, robust losses | SciPy's `least_squares`; Ceres optional |
| [HockSchittkowski] and a CUTE subset, read as `.nl` [Gay05] or from SIF (below) | NLP | Ipopt |
| [PGLibOPF]'s AC optimal power flow cases, read from MATPOWER files by `nesterov-bench` into a `NonlinearProblem` | sparse NLP | Ipopt |
| The [COPS] problems, written as nonlinear models (§14.11) from the report at scalable sizes | NLP: optimal control, shape, parameter estimation | Ipopt |
| [COCO]'s `bbob` noiseless suite, dimensions 2 to 20 | black box | pycma, PRIMA, BoTorch |
| [COCO]'s `bbob-noisy`, `bbob-constrained`, `bbob-mixint` and `bbob-largescale` suites | black box: noise (§14.9's noise models), constraints (COBYLA, constraint GPs), integer inputs, high dimension (TuRBO, CMA-ES) | pycma, PRIMA, BoTorch |
| [MoreWild09]: smooth, piecewise-smooth and noisy problems built on [MGH81]'s functions, by data profiles | derivative-free at small budgets (BOBYQA, Nelder–Mead) | PRIMA |
| Bayesian-optimization problems: BoTorch's synthetic functions (Branin, Hartmann-6, Ackley, Levy), constrained engineering design problems (welded beam, speed reducer, pressure vessel), and [LassoBench] | expensive black box: lengthscale priors, constraint GPs, TuRBO | BoTorch |
| The nonconvex continuous instances of [MINLPLib], which absorbed [GLOBALLib], and the nonconvex continuous part of [QPLIB] | global | SCIP, Couenne |
| Example polynomials of [GloptiPoly3] and [TSSOS] (Motzkin, Robinson, six-hump camel, Caprasse, Butcher, magnetism, heart), each over an explicit box containing its known minimizers (the source's box where it gives one) | moment and Shor bounds, as lower bounds | GloptiPoly or TSSOS optional; known optima |
| [MINLPLib] subset | MINLP | SCIP, Couenne |
| The convex instances of [MINLPLib], by its convexity flag | convex MINLP (outer approximation, §14.8) | Bonmin, SCIP |
| The mixed-integer nonconvex QP and QCQP instances of [QPLIB] | MINLP | SCIP, Couenne |
| Bi-objective convex problems generated by `nesterov-bench`: quadratic trade-offs and two-point Fermat–Weber location, whose fronts have closed forms, and mean–variance–turnover portfolios | several objectives (§14.7) | the closed forms; for portfolios, each point re-solved directly by the IPM |

**Format notes.** [VanderbeiAMPL] distributes AMPL `.mod` source, not `.nl`. Translating it needs
an AMPL binary, which `scripts/fetch-benchmarks.sh` must not depend on. PLAN M16.1 chooses between a
one-time translation kept as a pinned archive, if the models' terms allow it, and [CUTEst]'s SIF
problems read directly. MINLPLib distributes `.nl` files, so the global sets need no translation.

- **Metrics:** §17.3's for local methods, with every reference's point passed through this
  library's KKT verifier. For black-box methods, COCO's runtime distributions to fixed targets, and
  the final regret at a fixed budget, as medians over seeds. Every subset is chosen before any
  measurement and recorded in `bench/PINS` (§17.3).

---

## 15. Compile-time guarantees, collected

| # | Guarantee | Mechanism |
| :--- | :--- | :--- |
| 15.1 | Scaled and original quantities are never mixed; a solver's claim cannot be returned without being mapped back | A phantom `space` index on `Problem`, `Claim` and vectors; `enter` and `leave` are the only functions between spaces, and `leave` runs every `backward` of the stack it is given (§6.5) |
| 15.2 | An `Outcome` is always verified | Its data constructors are in `Nesterov.Outcome.Internal`, imported only by `Nesterov.Verify` and by `Nesterov.Outcome` (which defines the read-only synonyms and exports no constructor), and `verify` is the only function that makes one with a point or a certificate (§6.6); `refused` makes the point-free `Refused` (§5.4). Everyone else matches on unidirectional pattern synonyms exported from `Nesterov.Outcome`, which can read an outcome but not build one, so `Measures` taken from one outcome cannot be put into another. The same holds for `LocalOutcome` and `MixedOutcome` (§14.4, §13.3), which `Nesterov.Verify` builds from a claim or a search log (`verifyMixed`, `unsolved`). The `Report` is not evidence and is not part of an outcome; front ends return it beside one, in a `Result` (§5.4) (§2.6 rules 2, 4) |
| 15.3 | Dimensions agree inside the library | Phantom dimension tags introduced by one rank-2 function after validation (§4.1) |
| 15.4 | Row and column indices are not confused, nor original and presolved indices | Newtypes per index space |
| 15.5 | A `Problem` is well-formed | Parse, don't validate: `mkProblem` is the only constructor (§5.1) |
| 15.6 | No thunks in iterates or workspaces | `StrictData` in every record-defining module; unboxed arrays. The exceptions, marked lazy, are `Problem`'s `convex` and the two fields of its `ConvexityTest` (§5.1) |
| 15.7 | A session's handle does not escape, and a model's expressions do not | Rank-2 regions (§11.4, §12.6) |
| 15.8 | A program that is not DCP does not compile | §12 |
| 15.9 | Results exist only when solved | `Outcome` and `ModelOutcome` are sums carrying their evidence (§5.4) |
| 15.10 | Unchecked indexing is confined | hlint `functions:` restriction (§2.6 rule 6); the `checked` flag (§2.7) |
| 15.11 | A continuous model cannot acquire integer variables, and a mixed-integer or global outcome has no duals to read | `intVar` and its relatives exist only in `MixedModel`; constraints there return no `Dual` (§13.7). `dual` needs `Query 'WithDuals`, which only the convex entry points accept, so a `Dual` lifted into `MixedModel` or `NModel` by `liftModel` or `liftDCP` cannot be read there (§12.6). In `NModel`, where one model may go to a local or a global solver, `multiplier` returns `Maybe` (§14.11) |
| 15.12 | A local or heuristic answer cannot be read as a global one | One outcome type per grade of claim, with no conversion between them (§14.4, D19) |
| 15.13 | A difference-of-convex model splits into its convex and concave parts as declared | The typed DC interface carries both curvatures as indices (§14.7) |
| 15.14 | A black-box method cannot evaluate its objective itself, so its determinism does not depend on the evaluator | `ask` and `tell` are in `ST`; evaluation is outside (§14.9, D22) |

---

## 16. Testing

`tasty` with `tasty-quickcheck` (a fixed seed in CI, as in canopy) and `tasty-golden`.

### 16.1 Kernels

Every sparse kernel against a dense reference implementation on random matrices, including
structurally singular, duplicate-entry and empty cases. LDLᵀ: `‖PAPᵀ − LDLᵀ‖` small; with
regularization, the reported pivot replacements match those of the dense reference. Refinement
reaches its tolerance or reports that it stalled. Cones: projection is idempotent and satisfies
Moreau's identity `v = Π_K(v) − Π_{K*}(−v)`; barrier gradients and Hessians agree with finite
differences; the Nesterov–Todd scaling satisfies `Wᵀ⁻¹s = Wz`.

### 16.2 The robustness layer

- **The verifier** is tested against hand-computed cases and exact rational arithmetic on small
  problems, since everything else trusts it.
- **Transformations:** `backward` of an exact solution or certificate of the transformed problem is
  one for the original (§6.5), for random problems and random stacks of reductions.
- **Metamorphic properties**, the direct tests of robustness: an outcome's kind and objective value
  are unchanged (to tolerance) when rows and columns are permuted; when rows, columns or the
  objective are scaled by powers of two spanning twelve orders of magnitude (which the relative
  certificate tests of §6.6 make attainable in `Double`); when a redundant
  constraint or a duplicate row is added; when presolve, scaling or dualization is switched off.

### 16.3 Solvers

- **Known answers:** published optimal values for Netlib and Maros–Mészáros (§17.2), small
  problems with closed-form solutions per cone, and the infeasible Netlib set for certificates.
- **Differential:** every solver that can solve a problem agrees with every other on the optimal
  value, on random feasible, infeasible and unbounded instances.
- **Generators of hard instances:** rank-deficient equalities, degenerate vertices, weakly feasible
  and weakly infeasible cone problems, problems with no strictly complementary solution, data
  ranging over many magnitudes, near-parallel constraints.
- **The regression corpus** (`nesterov/test/corpus/`): every fixed bug adds its problem, with the
  expected outcome kind, objective and *iteration count*. Solvers are deterministic (§4.6), so an
  iteration count is an exact golden; a change to one is read before it is accepted, and the commit
  says why the new behaviour is right (canopy's rule 7).

### 16.4 The front end

`plan` is pure: a table of (request, classification) to expected plan, golden. Each capability
claim (§11.2) is exercised. Each fallback edge is exercised by a scripted solver that fails on
demand.

### 16.5 The modelling language

- **Should not compile:** `nesterov-model/test/rejects/*.hs`, each with the expected error text in
  its first line; `scripts/check-dcp-rejects.sh` compiles each and compares (§2.8 step 4).
- **Two implementations of the rules:** for every atom and every combination of argument indices,
  the type family's answer (demoted through singletons) equals `Dynamic.check`'s. This is
  exhaustive, since the indices are finite.
- **Atoms are what they claim:** each atom is evaluated numerically at random points and tested for
  the convexity, sign and monotonicity in its signature.
- **Canonicalization:** for each atom, solving `minimize atom(x) subject to x = x₀` returns the
  atom's value at `x₀`; and the continuous problems of [CVXPYBench], written in this language, reach
  the objective values CVXPY reports for them.

### 16.6 Against other solvers

Nightly, not in CI: the benchmark sets through Clarabel, OSQP, SCS and HiGHS (§17.4), with every
solver's output passed through this library's verifier. Disagreements in outcome kind are bugs
until explained.

---

## 17. Performance and benchmarks

### 17.1 Budgets and how they are kept

- **No allocation per iteration** in any solver, once set up. Enforced by the allocation gate
  (§2.8 step 8) on per-iteration benchmarks.
- **Factorization dominates** the interior-point method; its cost is that of §4.3's kernel. The
  target for the numeric LDLᵀ is within a factor of two of QDLDL compiled with `-O2`, on the KKT
  matrices of the Maros–Mészáros set. Missing it after profiling is D-deferred-1's trigger.
- **Targets relative to the reference solvers**, by shifted geometric mean of run time: within 3× of
  Clarabel on Maros–Mészáros at M3's exit, and within 2× on the sets of §17.2 at release; failure
  rates no worse than Clarabel's at `High` accuracy and OSQP's at `Low`. These are targets, not
  measurements, and §19.1 is the risk that they are missed.

### 17.2 Problem sets

Fetched by `scripts/fetch-benchmarks.sh` at pinned revisions with checksums (`bench/PINS`) into a
gitignored `_data/`. Nothing is vendored; each set's terms are in §22.4.

**Archive formats.** The script decompresses `.gz`, `.tar.gz` and `.zip` archives with the system's
`gzip`, `tar` and `unzip`, and expands [MeszarosLP]'s compressed MPS with the `emps` program that
the same site distributes, compiled by the script from its pinned C source. [DIMACS7] and
[LiuPataki18] distribute SeDuMi instances as MATLAB Level-5 `.mat` files, whose elements may be
`zlib`-compressed (`miCOMPRESSED`). `nesterov-bench` reads them with a small Level-5 reader over the
`zlib` package (a file in the HDF5-based v7.3 format is reported and skipped), and converts each
instance's SeDuMi cones `K.f`, `K.l`, `K.q`, `K.r` and `K.s` into a `Problem` directly, as `Zero`,
`NonNeg`, `SecondOrder` (a rotated cone by the usual linear map) and `Psd` blocks. It does not go
through `sdp` or SDPA (§5.1), which have no `SecondOrder` blocks, and [DIMACS7]'s mixed instances
(`nb*`, `nql*`, `qssp*`, `sched*`) need them.

[QPLIB] distributes each instance as `.qplib`, `.lp`, `.gms` and AMPL `.mod`, with no `.mps`, `.qps`,
`.cbf` or `.nl`. Its site lists exactly these four. `nesterov-io` has no `.lp` reader (§13.8), and
a `.mod` file would need AMPL to translate it (§14.12). So `nesterov-bench` reads `.qplib`, QPLIB's
own line-oriented text format of sparse triplets, which is built for standalone parsers
[QPLIB]. Its converter builds a `Problem`, or a `MixedProblem` when the instance has integer
variables, for instances with linear constraints. For instances with quadratic constraints, it
builds the expression graph that `Nesterov.IO.Nl` builds (§14.12). One converter therefore serves
all four uses of QPLIB: the continuous convex QPs of the table below, §13.9's convex MIQPs, and the
nonconvex continuous and mixed-integer sets of §14.12.

| Set | Class | Use |
| :--- | :--- | :--- |
| [OSQPBench]: seven generated classes (random QP, equality QP, portfolio, lasso, Huber, SVM, control), about 1400 problems over a wide range of sizes | QP | ADMM and IPM at `Low` and `Medium`; generators ported, same seeds where reproducible |
| [OSQPBench]: the Maros–Mészáros set [MM] | QP | The hard set, at `High`; the first exit condition (§18) |
| [OSQPBench]: lasso and Huber problems from SuiteSparse matrices | QP | Large and sparse |
| [OSQPBench]: parametric problems | QP | Sessions and warm starts (§11.4) |
| [CVXPYBench]: twelve seeded models over LP, QP, SOCP, SDP and MIP | mixed | The modelling language end to end; the MIP problems at M14 (§13.9) |
| The unconstrained problems of [MGH81], and the scalable functions of [Andrei08] at `n = 10³` and `10⁴` | smooth | The methods of §9; M7's exit, on the problems pinned for it (PLAN M7.1) |
| [LIBSVM] datasets: `rcv1.binary`, `news20.binary`, `E2006-tfidf` and a few small dense ones (`abalone`, `bodyfat`, `cpusmall`), read by a sparse-text loader in `nesterov-bench` | regression, classification | ℓ₂- and ℓ₁-regularized logistic regression and Huber regression for §9 and §9.4; lasso and elastic-net paths for §10.4 |
| [DIMACS1] minimum-cost flow: instances from the NETGEN, GRIDGEN and GOTO generators at pinned seeds, converted from DIMACS format to MPS by `nesterov-bench` | network LP | The network simplex (§10.8) against the dual simplex and HiGHS; M19's exit |
| MIPLIB 2017 subset, QPLIB convex MIQP, CBLIB mixed-integer [MIPLIB2017, QPLIB, CBLIB] | MILP, MIQP, MI-conic | Branch and cut (§13.9) |
| The LP relaxations of a MIPLIB 2017 subset [MIPLIB2017], integrality dropped | LP | PDHG at scale (§8.3), the IPM and the simplex; the archive §13.9 also uses |
| Netlib LP, feasible and infeasible [Netlib] | LP | IPM, simplex, certificates |
| Netlib's Kennington LPs [Netlib], and Mészáros's `stochlp`, `misc` and `infeas` sets [MeszarosLP] | LP | Multicommodity-network and stochastic LPs at scale; infeasible LPs beyond Netlib's for certificates |
| The continuous convex QPs of [QPLIB] | QP | Beyond Maros–Mészáros, from the archive §13.9 uses |
| CBLIB [CBLIB] | SOCP, exponential, power | Cones |
| SDPLIB [SDPLIB] | SDP | Semidefinite cones, chordal decomposition |
| The 7th DIMACS Challenge SDPs [DIMACS7]; max-cut and Lovász-ϑ SDPs on the [Gset] graphs, generated by `nesterov-bench`; Mittelmann's sparse SDP set [Mittelmann] | SDP | Chordal decomposition and clique merging (§7.3) at the sizes where they matter; splitting at scale |
| The weakly infeasible SDPs of [LiuPataki18] | SDP | Weak infeasibility: `Stalled` with its indication (§5.4), never `Solved` or a certificate |
| The example families of [Hypatia] (relative entropy, geometric programming, experimental design, ℓₚ-norm and generalized power cones, logistic and Poisson regression), as seeded generators in `nesterov-bench` | exponential, power, `GenPower` | The nonsymmetric cones, of which CBLIB has few and no `GenPower` |
| Mittelmann's LP and QP sets, and his SOCP, MISOCP and SDP sets [Mittelmann] | LP, QP, conic | Scale, at release |

### 17.3 Method

- **Micro:** `tasty-bench` suites per package (`Bench.*`, `-O2 -with-rtsopts=-T`), with baselines
  in `<package>/bench/baseline/ghc-<version>.csv`, regenerated only on purpose.
- **Macro:** `nesterov-bench run` takes a set, a solver and settings, and writes one JSON object per
  run: problem, solver, version, settings, outcome kind, the verifier's measures, iterations, set-up
  and solve time, set-backs and fallbacks.
- **Metrics**, those of [OSQP]'s evaluation: failure rate; shifted geometric mean of run time, with
  a failure counted at the time limit; and performance profiles [DolanMore]. A run counts as solved
  only if *this library's verifier* accepts the returned point at the requested accuracy, for every
  solver including the references, so that a loose claim is not rewarded.
- **Timing discipline**, from the harness defects that Primal's benchmark notes record (§3.7):
  - Every solver's set-up and solve are timed separately and reported with the same boundaries, so
    one solver's set-up is never inside the timer while another's is outside.
  - One discarded warm-up solve runs per problem. The first solve was about 1.6× slower there.
  - Times are stored in nanoseconds and rounded only for display. Rounding to 0.1 ms once reversed
    which solver was faster in a row.
  - Tracing is off in timed runs.
  - Runs of different solvers are interleaved in one session, because the references moved by 10
    to 17% between sessions on the same machine.
  - Whole sets are reported, never a subset of instances chosen afterwards.
  - A specialized solver (§10) is evaluated on instances other than those that motivated it.
- **Profiling** follows the project's Haskell performance practice: `tasty-bench` first, then
  ticky-ticky for allocation and `perf` for time, before any change.

### 17.4 Reference solvers

`bench/reference/` is a small Python harness, pinned (§2.8), that reads the same problem files,
runs Clarabel, OSQP, SCS and HiGHS directly (and MOSEK when a licence is present), and writes the
same JSONL. Primal [Primal] is an optional reference for CBLIB and SDPLIB, installed from its
PyPI wheel (§3.7). It is not a target of §17.1, and its published results are not used in place of
this harness's own runs. The harness runs nightly and by hand, and never in the required CI path. A converter to the
result layout of [CVXPYBench] is part of M12, so that results can be contributed there.

---

## 18. Milestones

| | Delivers | Exit condition |
| :--- | :--- | :--- |
| **M0** infrastructure | Seven package skeletons, prelude, common stanzas and check, layering lint with fixtures, ormolu, Haddock floor, allocation gate, notices check, CI, Renovate, bibliography verified | CI green on an empty-but-wired tree |
| **M1** kernels | `nesterov-linalg`: vectors, CSC, AMD, symbolic analysis, LDLᵀ with regularization and refinement, dense factorizations, Krylov methods, a symmetric indefinite LDLᵀ with pivoting (D28; off M3's path) | §16.1 passes; LDLᵀ within 2× of QDLDL on the benchmark matrices |
| **M2** problems | Conic and oracle forms, cones (`Zero`, `NonNeg`, `Box`), outcomes, the verifier, analysis, scaling, the transformation stack, QPS and MPS readers, the benchmark harness | Every Maros–Mészáros and Netlib problem loads; the verifier accepts reference solutions and rejects perturbed ones |
| **M3** interior point, LP and QP | The homogeneous embedding, predictor–corrector, the KKT solve, termination, certificates, `solve` | At least 130 of 138 Maros–Mészáros problems `Solved Full`; every Netlib infeasible problem returns a verified certificate |
| **M4** robustness | Presolve and postsolve, the dualizer, set-backs and remedies, the second chance, fallback plumbing, metamorphic tests | §16.2 passes; no problem solved at M3 is lost; failure rate on Maros–Mészáros no worse than Clarabel's |
| **M5** cones | `SecondOrder` with sparse expansion, `Psd` with chordal decomposition, `Exponential`, `Power`, `GenPower`; CBF and SDPA readers | At least 90% `Solved` on the CBLIB and SDPLIB subsets fixed in PLAN M5 |
| **M6** first-order | ADMM for QP with polishing; conic splitting with Anderson acceleration; PDHG | The [OSQPBench] classes at `Low` and `Medium` with failure rate no worse than OSQP's |
| **M7** smooth | Line searches, gradient and Newton methods, L-BFGS and L-BFGS-B, proximal methods | Known-answer suite; the unconstrained set of §17.2 ([MGH81] and [Andrei08]), as pinned in PLAN M7.1, to gradient tolerance |
| **M8** specialized | Active set, linear solve, least squares, structured regression, scalar problems | Each beats the general solver on its structure in the benchmarks |
| **M9** modelling language | `nesterov-model`: indices and families, atoms, `linear` operators, models, canonicalization, parameters, the dynamic interface | §16.5 passes; the [CVXPYBench] continuous problems match CVXPY's objective values |
| **M10** front end | Classification, capabilities, `plan`, fallbacks, sessions, tuned thresholds, `explain` | Automatic selection is within 10% of the best single solver's shifted geometric mean on every set |
| **M11** simplex | Sparse LU with updates, dual revised simplex, crossover | Netlib feasible set solved to a basic solution; crossover from IPM on all of it |
| **M12** release | The full benchmark campaign against the reference solvers, hardening from it, documentation, Hackage 0.1 | §17.1's release targets met or the gap explained in this document |
| **M13** MILP and MIQP | `MixedProblem`, the incumbent verifier and safe bounds, integer presolve, branch and cut over the dual simplex and active set, heuristics, SOS and semi-continuous branching, MPS integrality | The MILP and MIQP corpus at its known optima; the MIPLIB subset with a solved count no worse than half of HiGHS's |
| **M14** mixed-integer conic | Outer approximation with `K*` cuts, branch and bound over the IPM, disjunctions and their reformulations, CBF integrality, `MixedModel` in `nesterov-model` | The CBLIB mixed-integer subset with a solved count no worse than Pajarito's; the [CVXPYBench] MIP problems match |
| **M15** release 0.2 | The mixed-integer campaign, hardening, documentation | §13.9's sets reported against every reference |
| **M16** trust region and least squares | `LocalOutcome` and the KKT verifier, trust-region methods, nonlinear least squares with robust losses | Every Moré–Garbow–Hillstrom problem to gradient tolerance from its standard start; every NIST StRD nonlinear regression problem from both starts with at least as many correct digits as MINPACK |
| **M17** expressions and derivatives | `Nesterov.Expr` with nonlinear atoms, interval evaluation, reverse-mode gradients, sparse Jacobians and Hessians by coloring, nonlinear models, the `.nl` reader | Derivatives equal exact rational evaluation on random graphs; the cost ratios of [Griewank08] met by benchmark |
| **M18** local NLP | The interior-point NLP method with filter, inertia correction and restoration; SQP; multistart; selection | On Hock–Schittkowski and the CUTE subset, a failure rate no worse than Ipopt's plus five points |
| **M19** sequential convex and structure | The convex–concave procedure, multi-objective scalarization, the network simplex | [ShenDCCP]'s examples, written from the papers, reach the published values; the network simplex beats the dual simplex on the [DIMACS1] set of §17.2 |
| **M20** black box | `nesterov-blackbox`: ask/tell, Nelder–Mead, BOBYQA, COBYLA, CMA-ES, differential evolution, Bayesian optimization | On BBOB, CMA-ES and BOBYQA no worse than their references; Bayesian optimization no worse than BoTorch's default at small budgets (§14.12) |
| **M21** release 0.3 | The nonlinear and black-box campaign, hardening, documentation | §14.12's local and black-box sets reported against every reference |
| **M22** global optimization | Bound tightening, McCormick and αBB relaxations with outward rounding, spatial branching in the §13 search, Shor and moment bounds | On the MINLPLib nonconvex continuous and QPLIB nonconvex continuous subsets, a solved count no worse than half of SCIP's, and no reported optimum below a known one; no corrected moment bound on the polynomial set above its known optimum |
| **M23** MINLP | Integers in spatial branch and bound, convex MINLP by outer approximation, nonlinear `MixedModel` | On the MINLPLib subset, a solved count no worse than half of SCIP's |
| **M24** release 0.4 | The global campaign, hardening, documentation | §14.12's global sets reported against every reference |

M1 is the only strict prefix, except that M1.9–M1.11 and M1.13 may follow M3; M5.4 needs M1.9 and
M1.10 (its SVD), M6.5 and M6.9 need M1.11, and M7.7, M8.2, M8.5, M9.7 and M13.10 need M1.9. After M2
and M3.1 (the solver interface and drivers), the tracks M3→M4→M5, M6, M7, M8 and M9 are largely
independent; PLAN.md gives the edges, among them M7.12 on M3 and M5.7, M8.3 and M8.4 on M3, M9.7 on
M5.1, and M9.12 on M10.5. M11's sessions and crossover follow M10. M13 needs M11 (the dual simplex)
and M12; M14 needs M13, M5 and M9. M16 needs M7, M1.9–M1.11, M1.13, M8.2 and M10.6; M17 needs M9,
M13.1, M13.3 and M14.4; M18 needs M16, M17, M1.13 and M8.5; M19 needs M9.12, M10 and M11, and its
convex–concave procedure also M16 and M17; M20 needs M7.10, M1.9, M1.10 and M13.9's
`Nesterov.Random`. They are scheduled after M15 (D18), and M16.1, which checks the sources §14
cites (§22.5), comes before M17–M20. M16 needs nothing of §13, but M17 and through
it M18 use §13's `VarKind`, `MixedOutcome` and safe interval arithmetic and §13.7's
`MixedModelOutcome`, and M20 its generator. M22 needs M13, M14.1, M5, M17 and M18; M23 needs M22 and
M14.

---

## 19. Risks

### 19.1 Kernel speed in Haskell

GHC does not vectorize loops with its native code generator, and a sparse factorization is a loop
over indirect indices that punishes any boxing. *Mitigation:* the allocation gate from M1; a
benchmark against QDLDL as M1's exit; D-deferred-1 with a numeric trigger; and the linear solver is
an interface from the first step, so a backend swap does not touch the solvers.

### 19.2 Nonsymmetric cones

The exponential and power cones are where interior-point solvers most often fail, and [DA22]'s
scaling is intricate. *Mitigation:* the simpler dual scaling first, as a baseline that stays
available as a remedy (§7.5); CBLIB as the exit; conic splitting as the fallback.

### 19.3 The simplex is a project of its own

It is in scope for 0.1, and late on purpose (confirmed 2026-11-12). *Mitigation:* scheduled after everything it does not block; the front end and the benchmarks do not
depend on it; if it slips, rule 4 of §11.3 degrades to the interior-point method without crossover.

### 19.4 Ergonomics of the typed language

Type families returning `TypeError` report late (§12.2), inferred types of intermediate
expressions are large, and compile times may grow with model size. *Mitigation:* `Valid`
constraints at atoms; type synonyms for common indices; a compile-time benchmark of a
hundred-constraint model in M9; the dynamic interface for generated models.

### 19.5 Presolve bugs are silent

A wrong postsolve returns a plausible, wrong answer. *Mitigation:* the verifier runs in the original
space on every outcome (§6.6), so a wrong postsolve becomes a visible failure and a fallback to the
unpresolved problem, never a wrong `Solved`.

### 19.6 Benchmark sets move

*Mitigation:* pins with checksums (§2.8); the nightly job fails loudly on a missing archive.

### 19.7 Branch and cut is a project of its own, and its errors are quiet

A MIP solver's speed comes from decades of tuned presolve, cuts and heuristics, and its wrong answers
come from invalid cuts and unsafe pruning, which return a plausible objective with no visible
failure. *Mitigation:* after 0.1, so that it does not delay the continuous solvers; incumbents
verified and polished, pruning on bounds whose rigour reaches the outcome, so a result that rests
on a tolerance says so, and cuts never trusted for feasibility (§13.3); the brute-force tests of
§13.9; exit conditions relative to HiGHS and Pajarito, not to the commercial solvers.

### 19.8 Nonconvex optimization is three projects

Local NLP, global optimization and black-box methods each fill whole libraries (Ipopt, SCIP or
BARON, BoTorch). *Mitigation:* scheduled after release 0.2 (D18), in milestones that stand alone,
each with a release point; graded outcomes (D19), so an unfinished solver cannot claim more than it
proved; exit conditions relative to open-source references.

### 19.9 A sparse indefinite factorization in Haskell

The NLP interior-point method and the second-order verifier need exact inertia, which a
factorization without pivoting cannot give (§4.3), so a pivoting factorization is on the path of
M18 (D28). Delayed pivots make its fill and work data-dependent, which is harder to keep
allocation-free and fast than QDLDL's fixed pattern. *Mitigation:* it reuses §4.2's ordering and
symbolic analysis, with a reserve for delayed pivots sized from the benchmark matrices; dense fronts
use the dense Bunch–Kaufman of M1.9; the CUTE campaign of M18 reports delayed pivots and
reallocations per problem; the comparison target is MA57's published behaviour on the same
matrices, and D-deferred-1 covers a foreign backend if it is missed.

### 19.10 Global bounds computed in floating point

A relaxation whose coefficients were rounded the wrong way can cut off the global optimum, and
nothing visible fails. *Mitigation:* relaxation coefficients and interval bounds are rounded outward
(§14.8); the global solver's node bounds are `Safe`, or marked `WithinTolerance` where a variable
outside every nonconvex term is unbounded (D17); the exhaustive tests of §14.12; known optima
checked in every campaign.

### 19.11 Black-box methods are judged statistically

A Bayesian optimizer's quality is a distribution over seeds, which a CI gate cannot test cheaply.
*Mitigation:* CI checks determinism and exact goldens for fixed seeds, and the nightly job
measures quality over many seeds against the references (§14.12).

---

## 20. Decisions

### 20.1 Decided

| # | Decision | § |
| :--- | :--- | :--- |
| D1 | One conic form with a quadratic objective, Clarabel's and SCS 3's, between all producers and all conic solvers | §1.1, §0.3 |
| D2 | Robustness is one layer around every solver; only the verifier, in the original space, decides what is reported | §1.1, §6 |
| D3 | The interior-point method is the default solver | §1.1, §11.3 |
| D4 | Kernels are Haskell over unboxed arrays in `ST`, allocation-free per iteration; no C in the default build | §1.1, §4 |
| D5 | DCP is enforced by types; a runtime-checked interface covers data-dependent models | §1.1, §12 |
| D6 | `-O2` in the library stanzas of `nesterov-linalg`, `nesterov` and `nesterov-blackbox` | §2.4 |
| D7 | No effect system: pure drivers and `ST`, with an `IO` driver taking a deadline, a cancel check and a log callback | §2.7, §1.4 |
| D8 | Vectors are `Data.Vector.Storable`, so that memory is pinned for a future foreign backend | §4.1 |
| D9 | `Expr` is a phantom-indexed newtype over an untyped term, not a GADT; atom signatures are cross-checked against the dynamic checker | §12.2, §16.5 |
| D10 | `linear`'s containers and data types are used directly; its operators are re-exported under the same names with indexed types, because they are homogeneous in the scalar | §12.5 |
| D11 | Toolchain and repository conventions are canopy's | §2 |
| D12 | BSD-3-Clause for the project; code ported from an upstream keeps the upstream's licence per file, listed in `THIRD-PARTY-NOTICES.md` and checked in CI | §22.3 |
| D13 | Solvers are deterministic: no parallelism and fixed summation order, so iteration counts are goldens | §4.6, §16.3 |
| D14 | Tolerances are presets with a reduced tier, not independent knobs | §6.6 |
| D15 | The packages, split on dependency divergence | §2.1 |
| D16 | Mixed-integer programming is in scope (2026-12-03): MILP, convex MIQP and mixed-integer conic, with SOS, semi-continuous variables and disjunctions, after release 0.1 | §13 |
| D17 | A node is pruned on a verified certificate or a bound, each with its rigour recorded (a certificate closure is `Safe` only when interval evaluation over the node's box proves it); the outcome's rigour is the weakest it rests on, and the global solver's bounds are `Safe` except where an unbounded variable outside every nonconvex term forces the free-variable fallback, `WithinTolerance`; an incumbent is verified in the original space after polishing | §13.3, §14.8 |
| D18 | Nonconvex optimization is in scope (2026-12-09), after release 0.2: local NLP, trust regions, nonlinear least squares, the convex–concave procedure, multi-objective scalarization, black-box methods with Bayesian optimization, spatial branch and bound, and MINLP | §14 |
| D19 | Claims are graded: convex outcomes, `LocalOutcome`, `MixedOutcome` for global and mixed-integer search, `BlackBoxOutcome`; no outcome says more than its method proves | §1.1, §14.4 |
| D20 | Derivatives come from automatic differentiation over the expression graph, not from differentiating Haskell functions; the term moves to `Nesterov.Expr`, and the modelling package is renamed `nesterov-model` | §2.1, §14.3 |
| D21 | Randomized methods draw from a `splitmix` generator seeded from the settings, so D13 holds for them | §14.9 |
| D22 | Black-box methods are `ask`/`tell` state machines in `ST`; evaluation is the caller's | §1.4, §14.9 |
| D23 | `nesterov-blackbox` is a separate package | §2.1 |
| D24 | The LDLᵀ has an inertia mode that reports wrong-sign pivots instead of replacing them; it is a test of quasidefiniteness, not the factorization for nonconvex problems | §4.3 |
| D25 | A nonlinear problem that passes the DCP check is solved by the convex core | §14.10 |
| D26 | Network LPs get the network simplex; multi-objective problems are scalarized, with no Pareto-front method of their own | §10.8, §14.7 |
| D27 | The untyped term, its value-level DCP check, canonicalization and parameter maps live in `nesterov`; `nesterov-model` is the typed facade over them (2026-12-10) | §2.1, §12.6–§12.8 |
| D28 | A sparse symmetric indefinite LDLᵀ with `1×1` and `2×2` pivoting, delayed pivots and exact inertia, before M18; it replaced D-deferred-12 on 2026-12-10, because the factorization without pivoting cannot factor the NLP KKT matrix or the verifier's | §4.3, §14.4, §14.6 |
| D29 | DPP is checked at `compile` over the untyped term, not by the types: parameters are typed only by their declared sign and restricted to linear-coefficient and constant positions, and `resolveWith` checks each assignment's sign and finiteness (2026-12-11) | §12.7 |
| D30 | Convexity of `P` is tested on `P` alone (diagonal signs, zero rows, a shifted all-positive LDLᵀ on its support), by the front end before setup and by the verifier before `Solved`; never inferred from the KKT factorization, whose constraint term masks negative curvature. A `P` that `mkProblem` formed itself from nonnegatively weighted squares is convex by construction and skips the test. When that LDLᵀ is over the memory budget, or its shift is above `10⁻⁸`, the solve still runs, and its point is `Stopped ConvexityUnproved`, never `Solved` | §5.1, §6.6 |

### 20.2 Deferred

| # | Question | Trigger |
| :--- | :--- | :--- |
| D-deferred-1 | A foreign backend for the kernels (C LDLᵀ, BLAS/LAPACK, CHOLMOD or Pardiso), as separate packages behind the linear-solver interface | The Haskell LDLᵀ more than 2× slower than QDLDL after profiling (M1); or dense semidefinite blocks dominating a benchmark (M5) |
| D-deferred-2 | Do the published libraries keep depending on `nesterov-prelude`? | First Hackage release |
| D-deferred-3 | A supernodal factorization | Problems in §17.2 whose factorization time is dominated by dense fronts |
| D-deferred-4 | Genericity in the scalar type (single, double-double, exact) | A user needing it; or refinement in extended precision proving necessary for `High` on some set |
| D-deferred-5 | The general presolve eliminator on by default | Benchmarks at M4 showing a gain with no problem lost |
| D-deferred-6 | Multi-threading (factorization, cone blocks, a solver portfolio run concurrently), which gives up D13 unless made deterministic | Release targets met on one thread; a user with problems where it matters |
| D-deferred-7 | Splitting the solvers into packages | A solver gaining a dependency the others lack |
| D-deferred-8 | 32-bit indices in sparse matrices | Memory traffic showing in profiles of large problems |
| D-deferred-9 | Apache-2.0 for the whole project, which carries a patent grant and matches most upstreams | **Answered 2026-11-12**: no, BSD-3-Clause (D12). Reopen only if a port becomes large enough that per-file licences are awkward |
| D-deferred-10 | A QP solver of the proximal or augmented-Lagrangian family (§21.7) | The Maros–Mészáros failures at M4 concentrating on degenerate problems that such methods handle |
| D-deferred-11 | Conflict analysis, restarts and symmetry handling in branch and cut | The M13 campaign showing that the unsolved MIPLIB problems are dominated by infeasible subtrees or symmetry |
| D-deferred-12 | A sparse symmetric indefinite factorization with pivoting, in the manner of MA57 | **Answered 2026-12-10**: needed before M18 (D28), not deferred |
| D-deferred-13 | An augmented-Lagrangian NLP method | M18 failures concentrating on problems where constraint qualifications fail, which the interior-point method and SQP do not solve |
| D-deferred-14 | Sparse or approximate Gaussian processes, for Bayesian optimization beyond a few thousand observations | A user's budget past that size |
| D-deferred-15 | Multi-objective black-box methods (expected hypervolume improvement, NSGA-II) | A user with a nonconvex or black-box multi-objective problem |
| D-deferred-16 | Robust and stochastic convex programs; complementarity constraints and variational inequalities | A user need |
| D-deferred-17 | The `ad` package for the oracle form | A user whose functions cannot be written as expressions |

---

## 21. Future work

### 21.1 Mixed-integer programming

Moved into scope on 2026-12-03: §13 (D16). Nonconvex MIQP and integer problems with nonlinear
constraints followed on 2026-12-09 (§14.8, D18). What remains future: a parallel tree search
(§21.2, D-deferred-6), and integer problems whose constraints are oracles, not expressions.

### 21.2 Parallelism and GPUs

Supernodal multifrontal factorization on several cores (D-deferred-3, D-deferred-6); a concurrent
portfolio that races the plan's entries; PDHG and ADMM with their products on a GPU, which is where
first-order LP methods are competitive [cuPDLPx, PDLP25].

### 21.3 Differentiating through the solution

Derivatives of the solution with respect to the data by implicit differentiation of the optimality
conditions [DPP], exposed through the parameters of §12.7. The session already holds the factored
KKT matrix that the adjoint solve needs.

### 21.4 More of disciplined programming

Quasiconvex (DQCP) and geometric (DGP) programs as further index kinds; complex variables and
Hermitian semidefinite cones; more atoms.

### 21.5 Precision

Generic scalars (D-deferred-4): double-double refinement for ill-conditioned problems, and exact
rational certificates checked after a floating-point solve.

### 21.6 More cones and general convex programs

Cones defined by a barrier oracle, as in [Hypatia], which admits spectral and sum-of-squares cones
without extended formulations. The interior-point NLP method of §14.6 solves smooth convex
constraints given by oracles, but its claim is local (§14.4). An oracle cannot be checked for
convexity, so a global claim would need such a cone.

### 21.7 More solvers

Proximal interior-point and augmented-Lagrangian QP methods [PIQP, ProxQP, QPALM], which tolerate
degeneracy and infeasible subproblems (D-deferred-10); low-rank methods for large semidefinite
programs; stochastic and incremental first-order methods; automatic differentiation for the oracle
form through the `ad` package (D-deferred-17; expressions are differentiated by §14.3); a sparse
multifrontal QR with a column ordering such as COLAMD, for least squares too ill-conditioned for
the augmented system of §10.3.

### 21.8 Diagnosis

Irreducible infeasible subsystems from a certificate; sensitivity ranges from a basis; facial
reduction as a preprocessing step for the ill-posed cases that §5.4 can at present only indicate
[PFA17]. For a `Stalled` conic outcome, a verdict from two linear relaxations, after [Primal] (§3.7):
one outer, whose infeasibility proves the model's, and one inner, whose recession direction proves
unboundedness.

### 21.9 Reach

A C API and Python bindings, so that the library can be a CVXPY backend and appear in
[CVXPYBench] directly; code generation for embedded targets from a session (§3.2).

### 21.10 Beyond §14

Each with a trigger in §20.2: an augmented-Lagrangian NLP method (D-deferred-13); sparse Gaussian
processes (D-deferred-14); multi-objective black-box methods (D-deferred-15); robust and stochastic
programs, complementarity constraints and variational inequalities (D-deferred-16). Stochastic
gradient methods for training models stay out of scope. Optimal control is a user of §14.6, not a
product of its own.

---

## 22. References and attribution

Entries marked ✓ were checked against the publisher's, project's or author's page on 2026-11-12, or
on the later date §22.5 gives for them. The others are from memory and are to be checked before the
code that cites them is merged (§22.5).

### 22.1 Key resources, by component

Where to start for each part of the library. Full entries are in §22.2.

| Component | Read first | Then |
| :--- | :--- | :--- |
| Convex analysis, duality, Newton and barrier methods | [BV] | [NesterovBook], [NN94] |
| Interior point for (P) (§7) | [Clarabel], with its source | [CVXOPT], [ART03], [WrightPD], [Mehrotra92] |
| Homogeneous embedding (§7.1) | [AndersenHSD] | [AA00], [AY99], [SCS21], [Andersen00] |
| Nesterov–Todd scaling (§7.2) | [CVXOPT] | [NT97], [NT98] |
| Nonsymmetric cones (§7.2) | [DA22] | [ChenGoulart], [SkajaaYe], [Tuncel01], [BD22] |
| KKT systems and regularization (§4.3, §7.3) | [Vanderbei95], [DavisBook] | [AMD], [ECOS], [KDA96], [Ipopt] |
| Indefinite factorization with pivoting (§4.3) | [DuffReid83] | [MA57], [GVL] |
| Semidefinite cones and chordal sparsity (§7.3) | [VA15] | [COSMO] |
| Presolve (§6.2) | [AA95] | [Andersen95], [Achterberg20] |
| Scaling (§6.4) | [Ruiz01] | [OSQP] §5 |
| ADMM for QP (§8.1) | [OSQP] | [Banjac19], [ADMM] |
| Conic splitting (§8.2) | [SCS21] | [SCS16], [AA20] |
| PDHG (§8.3) | [PDLP] | [PDLP25], [cuPDLPx], [ChambollePock] |
| Line search and quasi-Newton (§9) | [NW] | [MoreThuente], [HagerZhang], [LBFGS], [LBFGSB] |
| Proximal methods (§9.4) | [Parikh14] | [FISTA], [Restart], [Beck] |
| Active set QP (§10.1) | [GoldfarbIdnani] | [DAQP] |
| Simplex and crossover (§10.5, §10.6) | [Maros] | [HiGHS], [ForrestGoldfarb], [AY96], [Andersen99] |
| DCP and canonicalization (§12) | [DCP] | [CVXPY], [CVXPYRewriting], [DPP], [Cookbook] |
| Cone representations of atoms (§12.3) | [Cookbook] | [BenTalNemirovski] |
| Robustness in practice (§3.6, §6) | [MosekDoc] | [AA00], [PFA17] |
| Benchmarking (§17) | [OSQP] §8 | [DolanMore], [OSQPBench] |
| Mixed-integer programming (§13) | [Achterberg07] | [Achterberg20], [Pajarito], [NeumaierShcherbina04], [Bonmin08] |
| Trust regions and nonlinear least squares (§14.6) | [ConnGouldToint] | [Steihaug83], [MoreSorensen83], [More78], [Transtrum12], [NW] ch. 10 |
| Automatic differentiation (§14.3) | [Griewank08] | [Gebremedhin05] |
| Interior-point NLP and SQP (§14.6) | [Ipopt] | [FletcherLeyffer02], [NWW09], [SNOPT] |
| Convex–concave procedure (§14.7) | [Lipp16] | [ShenDCCP] |
| Global optimization (§14.8) | [TawarmalaniSahinidis05] | [McCormick76], [alphaBB], [Belotti09], [Vigerske18] |
| Moment and sum-of-squares bounds (§14.8) | [Lasserre01] | [Parrilo03], [Shor87], [Jansson08] |
| Derivative-free methods (§14.9) | [ConnScheinbergVicente] | [GaoHan12], [Powell09], [Powell94], [Hansen16], [StornPrice97] |
| Bayesian optimization (§14.9) | [Garnett23] | [RasmussenWilliams], [Jones98], [Ament23], [BoTorch], [TuRBO], [Hvarfner24] |
| Network flows (§10.8) | [AhujaMagnantiOrlin] | |

### 22.2 Bibliography

**Books and monographs**

- [BV] S. Boyd, L. Vandenberghe. *Convex Optimization.* Cambridge University Press, 2004.
- [NW] J. Nocedal, S. J. Wright. *Numerical Optimization*, 2nd ed. Springer, 2006.
- [NesterovBook] Yu. Nesterov. *Lectures on Convex Optimization*, 2nd ed. Springer, 2018.
- [NN94] Yu. Nesterov, A. Nemirovskii. *Interior-Point Polynomial Algorithms in Convex Programming.* SIAM, 1994.
- [WrightPD] S. J. Wright. *Primal-Dual Interior-Point Methods.* SIAM, 1997.
- [BenTalNemirovski] A. Ben-Tal, A. Nemirovski. *Lectures on Modern Convex Optimization.* SIAM, 2001.
- [Beck] A. Beck. *First-Order Methods in Optimization.* SIAM, 2017.
- [DavisBook] T. A. Davis. *Direct Methods for Sparse Linear Systems.* SIAM, 2006.
- [GVL] G. H. Golub, C. F. Van Loan. *Matrix Computations*, 4th ed. Johns Hopkins University Press, 2013.
- [Higham02] N. J. Higham. *Accuracy and Stability of Numerical Algorithms*, 2nd ed. SIAM, 2002.
- [Maros] I. Maros. *Computational Techniques of the Simplex Method.* Kluwer, 2003.
- [LawsonHanson] C. L. Lawson, R. J. Hanson. *Solving Least Squares Problems.* Prentice-Hall, 1974.
- [Parikh14] N. Parikh, S. Boyd. Proximal algorithms. *Foundations and Trends in Optimization* 1(3), 2014.
- [ADMM] S. Boyd, N. Parikh, E. Chu, B. Peleato, J. Eckstein. Distributed optimization and statistical learning via the alternating direction method of multipliers. *Foundations and Trends in Machine Learning* 3(1), 2011.
- [VA15] L. Vandenberghe, M. S. Andersen. Chordal graphs and semidefinite optimization. *Foundations and Trends in Optimization* 1(4), 2015.
- [Cookbook] MOSEK ApS. *MOSEK Modeling Cookbook.* https://docs.mosek.com/modeling-cookbook/
- [Achterberg07] T. Achterberg. *Constraint Integer Programming.* PhD thesis, TU Berlin, 2007.

**Interior-point methods**

- [Clarabel] ✓ P. J. Goulart, Y. Chen. Clarabel: An interior-point solver for conic programs with quadratic objectives. arXiv:2405.12762, 2024.
- [ChenGoulart] Y. Chen, P. Goulart. An efficient implementation of interior-point methods for a class of nonsymmetric cones. arXiv, 2023.
- [CVXOPT] L. Vandenberghe. The CVXOPT linear and quadratic cone program solvers. Technical note, 2010.
- [ECOS] A. Domahidi, E. Chu, S. Boyd. ECOS: An SOCP solver for embedded systems. European Control Conference, 2013.
- [Mehrotra92] S. Mehrotra. On the implementation of a primal-dual interior point method. *SIAM J. Optim.* 2(4), 1992.
- [NT97] Yu. E. Nesterov, M. J. Todd. Self-scaled barriers and interior-point methods for convex programming. *Math. Oper. Res.* 22(1), 1997.
- [NT98] Yu. E. Nesterov, M. J. Todd. Primal-dual interior-point methods for self-scaled cones. *SIAM J. Optim.* 8(2), 1998.
- [SkajaaYe] A. Skajaa, Y. Ye. A homogeneous interior-point algorithm for nonsymmetric convex conic optimization. *Math. Programming* 150, 2015.
- [Tuncel01] L. Tunçel. Generalization of primal-dual interior-point methods to convex optimization problems in conic form. *Found. Comput. Math.* 1, 2001.
- [Hypatia] C. Coey, L. Kapelevich, J. P. Vielma. Solving natural conic formulations with Hypatia.jl. *INFORMS J. Comput.* 34(5), 2022.
- [Primal] ✓ G. Minardi. PrimalSolver, revision `9a7d987` (2026-12-03), with its algorithm guide (`algorithms/`), benchmark report (`BENCHMARKS.md`, `docs/benchmarks.md`) and notes (`docs/`). https://github.com/c-vision/Primal
- [DuffReid83] I. S. Duff, J. K. Reid. The multifrontal solution of indefinite sparse symmetric linear equations. *ACM Trans. Math. Software* 9(3), 1983.
- [MA57] I. S. Duff. MA57 — a code for the solution of sparse symmetric definite and indefinite systems. *ACM Trans. Math. Software* 30(2), 2004.
- [Ipopt] A. Wächter, L. T. Biegler. On the implementation of an interior-point filter line-search algorithm for large-scale nonlinear programming. *Math. Programming* 106, 2006.
- [IPX] ✓ L. Schork, J. Gondzio. Implementation of an interior point method with basis preconditioning. *Math. Programming Computation* 12, 603–635, 2020.
- [HiPO] ✓ F. Zanetti, J. Gondzio. A factorisation-based regularised interior point method using the augmented system. arXiv:2508.04370, 2025.

**MOSEK** (the sources of §3.6)

- [MosekDoc] ✓ MOSEK ApS. *MOSEK Optimizer API for C*, ch. 13 "Optimizers" (§13.1 presolve, §13.2 linear optimization, §13.3 conic optimization) and "Addressing numerical issues". https://docs.mosek.com/latest/capi/
- [AndersenHSD] ✓ E. D. Andersen. The homogeneous and self-dual model and algorithm for linear optimization. MOSEK Technical Report TR-1-2009. https://docs.mosek.com/whitepapers/homolo.pdf
- [AA00] ✓ E. D. Andersen, K. D. Andersen. The MOSEK interior point optimizer for linear programming: an implementation of the homogeneous algorithm. In *High Performance Optimization*, 197–232. Kluwer, 2000.
- [ART03] ✓ E. D. Andersen, C. Roos, T. Terlaky. On implementing a primal-dual interior-point method for conic quadratic optimization. *Math. Programming* 95(2), 2003.
- [DA22] ✓ J. Dahl, E. D. Andersen. A primal-dual interior-point algorithm for nonsymmetric exponential-cone optimization. *Math. Programming* 194, 341–370, 2022.
- [BD22] ✓ R. Badenbroek, J. Dahl. An algorithm for nonsymmetric conic optimization inspired by MOSEK. arXiv:2003.01546, 2020.
- [PFA17] ✓ F. Permenter, H. A. Friberg, E. D. Andersen. Solving conic optimization problems via self-dual embedding and facial reduction: a unified approach. *SIAM J. Optim.*, 1257–1282, 2017.
- [AA95] ✓ E. D. Andersen, K. D. Andersen. Presolving in linear programming. *Math. Programming* 71(2), 221–245, 1995.
- [Andersen95] ✓ E. D. Andersen. Finding all linearly dependent rows in large-scale linear programming. *Optimization Methods and Software* 6, 219–227, 1995.
- [KDA96] ✓ K. D. Andersen. A modified Schur complement method for handling dense columns in interior-point methods for linear programming. *ACM Trans. Math. Software* 22(3), 348–356, 1996.
- [AY96] ✓ E. D. Andersen, Y. Ye. Combining interior-point and pivoting algorithms. *Management Sci.* 42(12), 1719–1731, 1996.
- [AY98] ✓ E. D. Andersen, Y. Ye. A computational study of the homogeneous algorithm for large-scale convex optimization. *Comput. Optim. Appl.* 10, 243–269, 1998.
- [AY99] ✓ E. D. Andersen, Y. Ye. On a homogeneous algorithm for the monotone complementarity problem. *Math. Programming* 84(2), 375–399, 1999.
- [Andersen99] ✓ E. D. Andersen. On exploiting problem structure in a basis identification procedure for linear programming. *INFORMS J. Comput.* 11(1), 95–103, 1999.
- [Andersen00] ✓ E. D. Andersen. On primal and dual infeasibility certificates in a homogeneous model for convex optimization. *SIAM J. Optim.* 11(2), 380–388, 2000.
- [Andersen01] ✓ E. D. Andersen. Certificates of primal and dual infeasibility in linear programming. *Comput. Optim. Appl.* 20(2), 171–183, 2001.

**Linear algebra**

- [Vanderbei95] R. J. Vanderbei. Symmetric quasidefinite matrices. *SIAM J. Optim.* 5(1), 1995.
- [AMD] P. R. Amestoy, T. A. Davis, I. S. Duff. An approximate minimum degree ordering algorithm. *SIAM J. Matrix Anal. Appl.* 17(4), 1996.
- [Ruiz01] D. Ruiz. A scaling algorithm to equilibrate both rows and columns norms in matrices. Rutherford Appleton Laboratory, RAL-TR-2001-034, 2001.
- [LSQR] C. C. Paige, M. A. Saunders. LSQR: an algorithm for sparse linear equations and sparse least squares. *ACM Trans. Math. Software* 8(1), 1982.
- [LSMR] D. C.-L. Fong, M. Saunders. LSMR: an iterative algorithm for sparse least-squares problems. *SIAM J. Sci. Comput.* 33(5), 2011.

**First-order and splitting methods**

- [OSQP] ✓ B. Stellato, G. Banjac, P. Goulart, A. Bemporad, S. Boyd. OSQP: an operator splitting solver for quadratic programs. *Math. Programming Computation* 12(4), 637–672, 2020.
- [Banjac19] ✓ G. Banjac, P. Goulart, B. Stellato, S. Boyd. Infeasibility detection in the alternating direction method of multipliers for convex optimization. *J. Optim. Theory Appl.* 183(2), 490–519, 2019.
- [SCS16] ✓ B. O'Donoghue, E. Chu, N. Parikh, S. Boyd. Conic optimization via operator splitting and homogeneous self-dual embedding. *J. Optim. Theory Appl.* 169(3), 1042–1068, 2016.
- [SCS21] ✓ B. O'Donoghue. Operator splitting for a homogeneous embedding of the linear complementarity problem. *SIAM J. Optim.* 31(3), 1999–2023, 2021.
- [AA20] ✓ J. Zhang, B. O'Donoghue, S. Boyd. Globally convergent type-I Anderson acceleration for non-smooth fixed-point iterations. *SIAM J. Optim.* 30(4), 3170–3197, 2020.
- [COSMO] M. Garstka, M. Cannon, P. Goulart. COSMO: a conic operator splitting method for convex conic problems. *J. Optim. Theory Appl.* 190, 2021.
- [ChambollePock] A. Chambolle, T. Pock. A first-order primal-dual algorithm for convex problems with applications to imaging. *J. Math. Imaging Vision* 40, 2011.
- [PDLP] D. Applegate, M. Díaz, O. Hinder, H. Lu, M. Lubin, B. O'Donoghue, W. Schudy. Practical large-scale linear programming using primal-dual hybrid gradient. NeurIPS, 2021.
- [PDLP25] D. Applegate et al. PDLP: a practical first-order method for large-scale linear programming. arXiv, 2025.
- [cuPDLPx] ✓ H. Lu, Z. Peng, J. Yang. cuPDLPx: a further enhanced GPU-based first-order solver for linear programming. arXiv:2507.14051, 2025.
- [FISTA] A. Beck, M. Teboulle. A fast iterative shrinkage-thresholding algorithm for linear inverse problems. *SIAM J. Imaging Sci.* 2(1), 2009.
- [Nesterov83] Yu. Nesterov. A method for solving the convex programming problem with convergence rate O(1/k²). *Soviet Math. Doklady* 27, 1983.
- [Restart] B. O'Donoghue, E. Candès. Adaptive restart for accelerated gradient schemes. *Found. Comput. Math.* 15, 2015.

**Smooth, active-set and simplex methods**

- [LBFGS] D. C. Liu, J. Nocedal. On the limited memory BFGS method for large scale optimization. *Math. Programming* 45, 1989.
- [LBFGSB] R. H. Byrd, P. Lu, J. Nocedal, C. Zhu. A limited memory algorithm for bound constrained optimization. *SIAM J. Sci. Comput.* 16(5), 1995.
- [MoreThuente] J. J. Moré, D. J. Thuente. Line search algorithms with guaranteed sufficient decrease. *ACM Trans. Math. Software* 20(3), 1994.
- [HagerZhang] W. W. Hager, H. Zhang. A new conjugate gradient method with guaranteed descent and an efficient line search. *SIAM J. Optim.* 16(1), 2005.
- [GoldfarbIdnani] D. Goldfarb, A. Idnani. A numerically stable dual method for solving strictly convex quadratic programs. *Math. Programming* 27, 1983.
- [DAQP] D. Arnström, A. Bemporad, D. Axehill. A dual active-set solver for embedded quadratic programming using recursive LDLᵀ updates. *IEEE Trans. Automatic Control*, 2022.
- [Glmnet] J. Friedman, T. Hastie, R. Tibshirani. Regularization paths for generalized linear models via coordinate descent. *J. Stat. Software* 33(1), 2010.
- [HiGHS] ✓ Q. Huangfu, J. A. J. Hall. Parallelizing the dual revised simplex method. *Math. Programming Computation* 10(1), 119–142, 2018.
- [ForrestGoldfarb] J. J. Forrest, D. Goldfarb. Steepest-edge simplex algorithms for linear programming. *Math. Programming* 57, 1992.
- [QPALM] B. Hermans, A. Themelis, P. Patrinos. QPALM: a proximal augmented Lagrangian method for nonconvex quadratic programs. *Math. Programming Computation* 14, 2022.
- [ProxQP] A. Bambade, S. El-Kazdadi, A. Taylor, J. Carpentier. ProxQP: yet another quadratic programming solver for robotics and beyond. Robotics: Science and Systems, 2022.
- [PIQP] R. Schwan, Y. Jiang, D. Kuhn, C. N. Jones. PIQP: a proximal interior-point quadratic programming solver. IEEE Conference on Decision and Control, 2023.

**Modelling**

- [DCP] M. Grant, S. Boyd, Y. Ye. Disciplined convex programming. In *Global Optimization: From Theory to Implementation*. Springer, 2006.
- [CVXPY] S. Diamond, S. Boyd. CVXPY: a Python-embedded modeling language for convex optimization. *J. Machine Learning Research* 17(83), 2016.
- [CVXPYRewriting] A. Agrawal, R. Verschueren, S. Diamond, S. Boyd. A rewriting system for convex optimization problems. *J. Control and Decision* 5(1), 2018.
- [DPP] A. Agrawal, B. Amos, S. Barratt, S. Boyd, S. Diamond, J. Z. Kolter. Differentiable convex optimization layers. NeurIPS, 2019.

**Mixed-integer programming, benchmarking and data**

- [Achterberg20] T. Achterberg, R. E. Bixby, Z. Gu, E. Rothberg, D. Weninger. Presolve reductions in mixed integer programming. *INFORMS J. Comput.* 32(2), 2020.
- [AchterbergKochMartin05] T. Achterberg, T. Koch, A. Martin. Branching rules revisited. *Operations Research Letters* 33(1), 2005.
- [Balas79] E. Balas. Disjunctive programming. *Annals of Discrete Mathematics* 5, 1979.
- [BealeTomlin70] E. M. L. Beale, J. A. Tomlin. Special facilities in a general mathematical programming system for non-convex problems using ordered sets of variables. *Proc. 5th International Conference on Operational Research*, 1970.
- [Bonmin08] P. Bonami et al. An algorithmic framework for convex mixed integer nonlinear programs. *Discrete Optimization* 5(2), 2008.
- [CeriaSoares99] S. Ceria, J. Soares. Convex programming for disjunctive convex optimization. *Math. Programming* 86, 1999.
- [DRL05] E. Danna, E. Rothberg, C. Le Pape. Exploring relaxation induced neighborhoods to improve MIP solutions. *Math. Programming* 102, 2005.
- [FGL05] M. Fischetti, F. Glover, A. Lodi. The feasibility pump. *Math. Programming* 104, 2005.
- [Gomory60] R. E. Gomory. An algorithm for the mixed integer problem. RAND report RM-2597, 1960.
- [LYBV16] M. Lubin, E. Yamangil, R. Bent, J. P. Vielma. Extended formulations in mixed-integer convex programming. *IPCO*, 2016.
- [MarchandWolsey01] H. Marchand, L. A. Wolsey. Aggregation and mixed integer rounding to solve MIPs. *Operations Research* 49(3), 2001.
- [NeumaierShcherbina04] A. Neumaier, O. Shcherbina. Safe bounds in linear and mixed-integer linear programming. *Math. Programming* 99, 2004.
- [Pajarito] C. Coey, M. Lubin, J. P. Vielma. Outer approximation with conic certificates for mixed-integer convex problems. *Math. Programming Computation* 12, 2020.
- [DolanMore] E. D. Dolan, J. J. Moré. Benchmarking optimization software with performance profiles. *Math. Programming* 91, 2002.
- [OSQPBench] ✓ OSQP developers. *osqp_benchmarks.* https://github.com/osqp/osqp_benchmarks
- [CVXPYBench] ✓ CVXPY developers. *solver-benchmarks.* https://github.com/cvxpy/solver-benchmarks
- [MM] I. Maros, C. Mészáros. A repository of convex quadratic programming problems. *Optimization Methods and Software* 11, 1999.
- [Netlib] D. M. Gay. Electronic mail distribution of linear programming test problems. *Mathematical Programming Society COAL Newsletter* 13, 1985.
- [CBLIB] H. A. Friberg. CBLIB 2014: a benchmark library for conic mixed-integer and continuous optimization. *Math. Programming Computation* 8, 2016.
- [SDPLIB] B. Borchers. SDPLIB 1.2, a library of semidefinite programming test problems. *Optimization Methods and Software* 11, 1999.
- [MIPLIB2017] A. Gleixner et al. MIPLIB 2017: data-driven compilation of the 6th mixed-integer programming library. *Math. Programming Computation* 13, 2021.
- [Meyer74] R. R. Meyer. On the existence of optimal solutions to integer and mixed-integer programming problems. *Math. Programming* 7, 1974.
- [QPLIB] F. Furini et al. QPLIB: a library of quadratic programming instances. *Math. Programming Computation* 11, 2019.
- [Mittelmann] H. D. Mittelmann. Benchmarks for optimization software. https://plato.asu.edu/bench.html
- [MeszarosLP] ✓ C. Mészáros. LP test problem collection. http://old.sztaki.hu/~meszaros/public_ftp/lptestset/ (subdirectories `stochlp`, `misc`, `infeas`, `problematic`, `New`; files in compressed MPS, expanded by the `emps` program distributed there).
- [DIMACS7] ✓ G. Pataki, S. Schmieta. The DIMACS library of mixed semidefinite-quadratic-linear programs. 7th DIMACS Implementation Challenge, 1999; no longer maintained. https://archive.dimacs.rutgers.edu/Challenges/Seventh/Instances/ (SeDuMi `.mat` format).
- [Gset] ✓ The G-set graphs, generated with G. Rinaldi's graph generator `rudy` and distributed by Y. Ye. https://web.stanford.edu/~yyye/yyye/Gset/ (with `rudy.c`); mirrored in the SuiteSparse collection's `Gset` group.
- [LiuPataki18] ✓ M. Liu, G. Pataki. Exact duals and short certificates of infeasibility and weak infeasibility in conic linear programming. *Math. Programming* 167, 435–480, 2018. arXiv:1507.00290. Instances, in SeDuMi format: https://gaborpataki.web.unc.edu/problem-instances/infeasible-and-weakly-infeasible-sdps/
- [LIBSVM] ✓ C.-C. Chang, C.-J. Lin. LIBSVM: a library for support vector machines. *ACM Trans. Intell. Syst. Technol.* 2(3), 27:1–27:27, 2011. Datasets: https://www.csie.ntu.edu.tw/~cjlin/libsvmtools/datasets/

**Nonconvex optimization** (§14; added 2026-12-09, none yet checked)

- [ConnGouldToint] A. R. Conn, N. I. M. Gould, Ph. L. Toint. *Trust-Region Methods.* SIAM, 2000.
- [Steihaug83] T. Steihaug. The conjugate gradient method and trust regions in large scale optimization. *SIAM J. Numer. Anal.* 20(3), 1983.
- [MoreSorensen83] J. J. Moré, D. C. Sorensen. Computing a trust region step. *SIAM J. Sci. Stat. Comput.* 4(3), 1983.
- [More78] J. J. Moré. The Levenberg–Marquardt algorithm: implementation and theory. In *Numerical Analysis*, Lecture Notes in Mathematics 630. Springer, 1978.
- [Transtrum12] M. K. Transtrum, J. P. Sethna. Improvements to the Levenberg–Marquardt algorithm for nonlinear least-squares minimization. arXiv:1201.5885, 2012.
- [Triggs00] B. Triggs, P. McLauchlan, R. Hartley, A. Fitzgibbon. Bundle adjustment — a modern synthesis. In *Vision Algorithms: Theory and Practice*. Springer, 2000.
- [Griewank08] A. Griewank, A. Walther. *Evaluating Derivatives*, 2nd ed. SIAM, 2008.
- [Gebremedhin05] A. H. Gebremedhin, F. Manne, A. Pothen. What color is your Jacobian? Graph coloring for computing derivatives. *SIAM Review* 47(4), 2005.
- [FletcherLeyffer02] R. Fletcher, S. Leyffer. Nonlinear programming without a penalty function. *Math. Programming* 91, 2002.
- [NWW09] J. Nocedal, A. Wächter, R. A. Waltz. Adaptive barrier update strategies for nonlinear interior methods. *SIAM J. Optim.* 19(4), 2009.
- [SNOPT] P. E. Gill, W. Murray, M. A. Saunders. SNOPT: an SQP algorithm for large-scale constrained optimization. *SIAM J. Optim.* 12(4), 2002.
- [RinnooyKanTimmer87] A. H. G. Rinnooy Kan, G. T. Timmer. Stochastic global optimization methods, part II: multi level methods. *Math. Programming* 39, 1987.
- [JoeKuo08] S. Joe, F. Y. Kuo. Constructing Sobol sequences with better two-dimensional projections. *SIAM J. Sci. Comput.* 30(5), 2008.
- [Lipp16] T. Lipp, S. Boyd. Variations and extension of the convex–concave procedure. *Optimization and Engineering* 17, 2016.
- [ShenDCCP] X. Shen, S. Diamond, Y. Gu, S. Boyd. Disciplined convex-concave programming. IEEE Conference on Decision and Control, 2016.
- [Ehrgott05] M. Ehrgott. *Multicriteria Optimization*, 2nd ed. Springer, 2005.
- [McCormick76] G. P. McCormick. Computability of global solutions to factorable nonconvex programs: part I — convex underestimating problems. *Math. Programming* 10, 1976.
- [alphaBB] C. S. Adjiman, S. Dallwig, C. A. Floudas, A. Neumaier. A global optimization method, αBB, for general twice-differentiable constrained NLPs. *Computers and Chemical Engineering* 22(9), 1998.
- [TawarmalaniSahinidis05] M. Tawarmalani, N. V. Sahinidis. A polyhedral branch-and-cut approach to global optimization. *Math. Programming* 103, 2005.
- [Belotti09] P. Belotti, J. Lee, L. Liberti, F. Margot, A. Wächter. Branching and bounds tightening techniques for non-convex MINLP. *Optimization Methods and Software* 24(4–5), 2009.
- [Vigerske18] S. Vigerske, A. Gleixner. SCIP: global optimization of mixed-integer nonlinear programs in a branch-and-cut framework. *Optimization Methods and Software* 33(3), 2018.
- [Lasserre01] J. B. Lasserre. Global optimization with polynomials and the problem of moments. *SIAM J. Optim.* 11(3), 2001.
- [Parrilo03] P. A. Parrilo. Semidefinite programming relaxations for semialgebraic problems. *Math. Programming* 96, 2003.
- [Shor87] N. Z. Shor. Quadratic optimization problems. *Soviet J. Computer and Systems Sciences* 25, 1987.
- [Jansson08] C. Jansson, D. Chaykin, C. Keil. Rigorous error bounds for the optimal value in semidefinite programming. *SIAM J. Numer. Anal.* 46(1), 2008.
- [ConnScheinbergVicente] A. R. Conn, K. Scheinberg, L. N. Vicente. *Introduction to Derivative-Free Optimization.* SIAM, 2009.
- [GaoHan12] F. Gao, L. Han. Implementing the Nelder–Mead simplex algorithm with adaptive parameters. *Comput. Optim. Appl.* 51, 2012.
- [Powell09] M. J. D. Powell. The BOBYQA algorithm for bound constrained optimization without derivatives. Report DAMTP 2009/NA06, University of Cambridge, 2009.
- [Powell94] M. J. D. Powell. A direct search optimization method that models the objective and constraint functions by linear interpolation. In *Advances in Optimization and Numerical Analysis*. Kluwer, 1994.
- [Hansen16] N. Hansen. The CMA evolution strategy: a tutorial. arXiv:1604.00772, 2016.
- [StornPrice97] R. Storn, K. Price. Differential evolution — a simple and efficient heuristic for global optimization over continuous spaces. *J. Global Optim.* 11, 1997.
- [RasmussenWilliams] C. E. Rasmussen, C. K. I. Williams. *Gaussian Processes for Machine Learning.* MIT Press, 2006.
- [Garnett23] R. Garnett. *Bayesian Optimization.* Cambridge University Press, 2023.
- [Jones98] D. R. Jones, M. Schonlau, W. J. Welch. Efficient global optimization of expensive black-box functions. *J. Global Optim.* 13, 1998.
- [Srinivas10] N. Srinivas, A. Krause, S. Kakade, M. Seeger. Gaussian process optimization in the bandit setting: no regret and experimental design. ICML, 2010.
- [Ament23] S. Ament, S. Daulton, D. Eriksson, M. Balandat, E. Bakshy. Unexpected improvements to expected improvement for Bayesian optimization. NeurIPS, 2023.
- [BoTorch] M. Balandat et al. BoTorch: a framework for efficient Monte-Carlo Bayesian optimization. NeurIPS, 2020.
- [TuRBO] D. Eriksson, M. Pearce, J. Gardner, R. D. Turner, M. Poloczek. Scalable global optimization via local Bayesian optimization. NeurIPS, 2019.
- [Hvarfner24] C. Hvarfner, E. O. Hellsten, L. Nardi. Vanilla Bayesian optimization performs great in high dimensions. ICML, 2024.
- [AhujaMagnantiOrlin] R. K. Ahuja, T. L. Magnanti, J. B. Orlin. *Network Flows.* Prentice Hall, 1993.
- [MGH81] J. J. Moré, B. S. Garbow, K. E. Hillstrom. Testing unconstrained optimization software. *ACM Trans. Math. Software* 7(1), 1981.
- [HockSchittkowski] W. Hock, K. Schittkowski. *Test Examples for Nonlinear Programming Codes.* Lecture Notes in Economics and Mathematical Systems 187. Springer, 1981.
- [CUTEst] N. I. M. Gould, D. Orban, Ph. L. Toint. CUTEst: a constrained and unconstrained testing environment with safe threads. *Comput. Optim. Appl.* 60, 2015.
- [VanderbeiAMPL] R. J. Vanderbei. AMPL models of the CUTE and Hock–Schittkowski test problems. https://vanderbei.princeton.edu/ampl/nlmodels/
- [NISTStRD] National Institute of Standards and Technology. Statistical Reference Datasets, nonlinear regression. https://www.itl.nist.gov/div898/strd/
- [COCO] N. Hansen, A. Auger, R. Ros, O. Mersmann, T. Tušar, D. Brockhoff. COCO: a platform for comparing continuous optimizers in a black-box setting. *Optimization Methods and Software* 36(1), 2021.
- [MINLPLib] MINLPLib: a library of mixed-integer and continuous nonlinear programming instances. https://www.minlplib.org
- [GLOBALLib] GAMS World. GLOBALLib. Formerly at gamsworld.org, which no longer serves it; its instances are distributed in `.nl` form by [MINLPLib].
- [GloptiPoly3] D. Henrion, J.-B. Lasserre, J. Löfberg. GloptiPoly 3: moments, optimization and semidefinite programming. *Optimization Methods and Software* 24(4–5), 2009.
- [TSSOS] J. Wang, V. Magron, J.-B. Lasserre. TSSOS: a moment-SOS hierarchy that exploits term sparsity. *SIAM J. Optim.* 31(1), 2021.
- [Andrei08] N. Andrei. An unconstrained optimization test functions collection. *Advanced Modeling and Optimization* 10(1), 2008.
- [DIMACS1] D. S. Johnson, C. C. McGeoch (eds.). *Network Flows and Matching: First DIMACS Implementation Challenge.* DIMACS Series 12, AMS, 1993. Generators and instances: http://archive.dimacs.rutgers.edu/pub/netflow/
- [Gay05] D. M. Gay. Writing `.nl` files. Sandia National Laboratories, SAND2005-7907P, 2005.
- [BAL] ✓ S. Agarwal, N. Snavely, S. M. Seitz, R. Szeliski. Bundle adjustment in the large. *ECCV*, 2010. https://grail.cs.washington.edu/projects/bal/ (the page states no terms of use).
- [PGLibOPF] ✓ S. Babaeinejadsarookolaee et al. The power grid library for benchmarking AC optimal power flow algorithms. arXiv:1908.02788, 2019. https://github.com/power-grid-lib/pglib-opf (data CC-BY-4.0, code MIT).
- [COPS] ✓ E. D. Dolan, J. J. Moré, T. S. Munson. Benchmarking optimization software with COPS 3.0. Argonne National Laboratory, ANL/MCS-TM-273, 2004.
- [MoreWild09] ✓ J. J. Moré, S. M. Wild. Benchmarking derivative-free optimization algorithms. *SIAM J. Optim.* 20(1), 172–191, 2009. https://www.mcs.anl.gov/~wild/dfo/benchmarking
- [LassoBench] ✓ K. Šehić, A. Gramfort, J. Salmon, L. Nardi. LassoBench: a high-dimensional hyperparameter optimization benchmark suite for lasso. *AutoML Conference*, PMLR 188, 2022. https://github.com/ksehic/LassoBench

### 22.3 Software, licences and the attribution policy

| Software | Licence | Relation to this project |
| :--- | :--- | :--- |
| Clarabel.rs ✓ https://github.com/oxfordcontrol/Clarabel.rs | Apache-2.0 | Primary reference for §7. Algorithm from [Clarabel]; default magnitudes from its documented settings; source consulted |
| OSQP https://osqp.org | Apache-2.0 | Algorithm of §8.1 from [OSQP] |
| QDLDL ✓ https://github.com/osqp/qdldl | Apache-2.0; no NOTICE file in the repository | **Ported**: the LDLᵀ of §4.3 follows its algorithm |
| SCS ✓ https://github.com/cvxgrp/scs | MIT | Algorithm of §8.2 from [SCS21]; cone projections |
| HiGHS ✓ https://github.com/ERGO-Code/HiGHS | MIT | Design reference for §10.5, §10.6 and §13; default MIP tolerances (§13.6); reference solver |
| SCIP https://scipopt.org | Apache-2.0 | Reference solver for §13; design per [Achterberg07] |
| Pajarito.jl https://github.com/jump-dev/Pajarito.jl | MPL-2.0 | Algorithm of §13.5's outer approximation from [Pajarito]; reference solver |
| SuiteSparse AMD https://github.com/DrTimothyAldenDavis/SuiteSparse | BSD-3-Clause | **Ported**: the ordering of §4.2 follows [AMD] and its reference implementation |
| CVXPY https://www.cvxpy.org | Apache-2.0 | Atom library and canonicalizations as a reference for §12 |
| `linear` ✓ https://hackage.haskell.org/package/linear | BSD-3-Clause | Dependency of `nesterov-model`; operator names and fixities mirrored (§12.5) |
| ECOS, CVXOPT | GPL-3.0 | **Papers and documentation only.** Their source is not consulted for code, because the licence is incompatible with this project's |
| PrimalSolver ✓ https://github.com/c-vision/Primal | Apache-2.0 | Prior art (§3.7): documentation and benchmark notes read; source consulted for design only, nothing ported. Optional benchmark reference (§17.4) |
| MOSEK | proprietary | Public documentation and papers only (§3.6) |
| Ipopt https://github.com/coin-or/Ipopt | EPL-2.0 | Algorithm of §14.6 from [Ipopt]; documentation and paper; nothing ported. Reference solver |
| Couenne https://github.com/coin-or/Couenne | EPL-1.0 | Design reference for §14.8 from [Belotti09]; reference solver |
| BoTorch ✓ https://github.com/meta-pytorch/botorch | MIT | Design reference for §14.9 from [BoTorch, Ament23]; reference solver. **Ported**: its synthetic test functions (§14.12) |
| Bonmin ✓ https://github.com/coin-or/Bonmin | EPL-2.0 | Reference solver for convex MINLP (§14.12) |
| Hypatia.jl ✓ https://github.com/jump-dev/Hypatia.jl | MIT | **Ported**: its example families, as benchmark generators in `nesterov-bench` (§17.2) |
| LassoBench ✓ https://github.com/ksehic/LassoBench | MIT | Benchmark, run in `bench/reference/` (§14.12) |
| pycma https://github.com/CMA-ES/pycma | BSD-3-Clause | Algorithm of §14.9 from [Hansen16]; reference solver |
| PRIMA https://github.com/libprima/prima | BSD-3-Clause | Modern implementation of Powell's methods; reference for BOBYQA and COBYLA (§14.9) |
| MINPACK, through SciPy https://scipy.org | BSD-3-Clause | Reference for nonlinear least squares (§14.12) |
| COCO https://github.com/numbbo/coco | BSD-3-Clause | **Ported**: the `bbob`, `bbob-noisy`, `bbob-constrained`, `bbob-mixint` and `bbob-largescale` test functions (§14.12) |
| DCCP https://github.com/cvxgrp/dccp | GPL-3.0, as reported in issue #2; checked in PLAN M16.1 | **Papers only** (item 3): M19's examples are written from [ShenDCCP] and [Lipp16], not ported from its source or examples |

**Policy** (D12).

1. Algorithms are implemented from the published papers. Every algorithmic module's Haddock names
   its sources by the keys above.
2. A module that follows an upstream implementation closely enough to be a port says so in its
   header, with the upstream's name, URL, version or commit, licence and copyright line, and a
   statement of what was changed (as Apache-2.0 §4 requires). That file is under the upstream's
   licence. `THIRD-PARTY-NOTICES.md` lists every such file with the full licence texts, and
   `scripts/check-notices.py` keeps the list and the headers in agreement (§2.8 step 9), for every
   package, published or not. A published package whose source distribution contains such a file,
   in its library or in a test suite (since `cabal sdist` ships both), states it in its `.cabal`
   file. Its `license`
   field is the SPDX conjunction of the project's licence and the upstream's: `nesterov-linalg`
   has `BSD-3-Clause AND Apache-2.0`, for the port of QDLDL (§4.3). Its `license-files` lists
   every licence text, and its `extra-doc-files` lists the upstream's NOTICE file if it has one, as
   Apache-2.0 §4(d) requires. `scripts/check-notices.py` checks that every published package
   holding a ported file has these fields, and `cabal check` checks their syntax (PLAN M1.6,
   M12.5). `nesterov-bench` is not published, so its ported files (Hypatia.jl's for M5.8, COCO's
   for M20.2, BoTorch's for M20.12, where they land there) need the headers and the notices rows
   only; its `license` field stays the project's. `nesterov-blackbox` is published, so a ported
   file in its test suite needs the fields.
3. Nothing is taken from GPL-licensed source.
4. Default parameter values taken from another solver are documented at the setting with the
   solver and version they came from.
5. The README names the solvers this library is modelled on, and asks users who publish results to
   cite the papers of the algorithms they used; `Report` (§5.4) lists them for a given solve.
6. Benchmark results that compare against other solvers state versions, settings and hardware, and
   use each solver's defaults unless stated.

### 22.4 Data

Benchmark problems are fetched, not redistributed (§17.2). Each set's source and terms are recorded
next to its pin in `bench/PINS` when the set is first added (PLAN M2.9), and results cite the set's
paper: [MM], [Netlib], [CBLIB], [SDPLIB], [OSQPBench], [CVXPYBench], [Mittelmann], [MIPLIB2017],
[QPLIB], [MeszarosLP], [DIMACS7], [Gset], [LiuPataki18], [LIBSVM], and for §14.12 the sets
it lists. A set whose terms do not allow fetching for benchmarking is dropped, and its row is
removed from §17.2 or §14.12 in the step that finds this out. Sets generated from a paper's
formulas, such as [COPS], [MoreWild09] and the bi-objective problems, need no terms.

### 22.5 What was checked

Checked on 2026-11-12 against the sources: the feature descriptions of Clarabel, OSQP, SCS, HiGHS
and CVXPY in §3.1–§3.5; every statement about MOSEK in §3.6 against [MosekDoc], [AndersenHSD] and
MOSEK's own publication list; Clarabel's settings; the contents of [OSQPBench] and [CVXPYBench]; the
✓ entries above; the description of Primal in §3.7 against its repository at `9a7d987`
(2026-12-03, checked that day); and the type-level claims of §12.2 and §12.5 by compiling a prototype.

Not yet checked: bibliographic details of the unmarked entries; the licences of OSQP,
SuiteSparse AMD, CVXPY, ECOS, CVXOPT, SCIP and Pajarito.jl, which are stated from memory; the
solver defaults quoted in §13.6; the terms of the benchmark
sets. PLAN M0.9 checks all three before any code cites them. The description of what [AA00] and
[ART03] contain beyond their titles (§3.6 items 1 and 9) is from memory of the papers and is checked
in the same step.

Everything §14 added on 2026-12-09 is from memory: the "Nonconvex optimization" entries of §22.2,
the licences of the software rows for Ipopt through COCO in §22.3, the terms of the benchmark sets
of §14.12, and every statement in §3.8 about what another system does. PLAN M16.1 checks them
before any code cites them.

The review of 2026-12-10 (issues #1 and #2) added, also from memory: [Meyer74], [DuffReid83],
[MA57], [GloptiPoly3], [TSSOS], [Andrei08] and [DIMACS1]; the DCCP row of §22.3, whose licence is
as the issue reported it; and the rows of §14.12 and §17.2 that cite them. [Meyer74] is checked
in PLAN M0.9's way before M13 cites it, [DuffReid83] and [MA57] before M1.13, [MGH81] and
[Andrei08] before M7.1, and the rest in M16.1.

The second round of that review (the comment on PR #3, 2026-12-10) added the benchmark sets that
the first round had deferred, and they were checked on 2026-12-10 against their publishers' and
projects' pages. The ✓ entries [MeszarosLP], [DIMACS7], [Gset], [LiuPataki18], [LIBSVM], [BAL],
[PGLibOPF], [COPS], [MoreWild09] and [LassoBench], and the ✓ software rows for QDLDL, BoTorch,
Bonmin, Hypatia.jl and LassoBench, are those checked. Four corrections came out of the check:

- Mészáros's collection has no `kennington` directory, so those LPs come from Netlib.
- The G-set graphs are distributed by Y. Ye. They are not attributed to Helmberg and Rendl.
- Liu and Pataki publish their instances as files, so M5.5 fetches them.
- The Online QP Benchmark Collection, distributed with qpOASES, is no longer served: its pages
  return 404 and no mirror was found. It was dropped under §22.4's rule, together with the
  qpOASES row of §22.3. PLAN M8.7 uses [OSQPBench]'s parametric control problems instead.

Still from memory are three things. One is the source of §14.12's engineering design problems,
checked in M16.1. Another is the data terms of [BAL] and of the [LIBSVM] datasets, whose pages
state none: [LIBSVM]'s are checked when it is first pinned (PLAN M7.12, before release 0.1), as
§22.4 requires, and [BAL]'s in M16.1. The third is whether the [COPS] report's formulations may be
reimplemented, checked in M16.1.

PLAN M0.9 checks only what is cited before M16: the entries and rows that the paragraphs above do
not assign to M16.1 or to a later milestone. M16.1 runs first after release 0.2, and M17, M18,
M19 and M20 each wait for it, since their code cites what it checks. That `license:` accepts the
SPDX conjunction of §22.3 item 2 was checked only against Cabal-syntax's SPDX grammar, which has
`AND` from `cabal-version: 2.2`; PLAN M12.5's `cabal check` confirms it.
