# nesterov

An optimization library in Haskell with a convex core. **M0 (infrastructure) is done, and M1
(kernels) is under way** ([`PLAN.md`](./PLAN.md)). [`DESIGN.md`](./DESIGN.md) is the architecture and is ahead of the code.
Where the two disagree, the design is the intent and the code is behind. Conventions are canopy's
(`../canopy`) on purpose (§2, D11).

| Package | What it is |
| :--- | :--- |
| [`nesterov-prelude/`](./nesterov-prelude/CLAUDE.md) | `Nesterov.Prelude`: relude through mixins (§2.3). |
| [`nesterov-linalg/`](./nesterov-linalg/CLAUDE.md) | `Nesterov.LinAlg.*`: the kernels (§4). |
| [`nesterov/`](./nesterov/CLAUDE.md) | `Nesterov.*`: problem forms, robustness layer, solvers, front end (§5–§11, §13, §14). |
| [`nesterov-model/`](./nesterov-model/CLAUDE.md) | `Nesterov.DCP.*`, `Nesterov.Model.Nonlinear.*`: the modelling language (§12, §14.11). |
| [`nesterov-io/`](./nesterov-io/CLAUDE.md) | `Nesterov.IO.*`: file formats (§13.8, §14.12). |
| [`nesterov-blackbox/`](./nesterov-blackbox/CLAUDE.md) | `Nesterov.BlackBox.*`: ask/tell methods (§14.9). |
| [`nesterov-bench/`](./nesterov-bench/CLAUDE.md) | The benchmark harness (§17), and the regression corpus's runner (§16.3). Not published. |

| Path | What it is |
| :--- | :--- |
| `cabal.project` | Lists the seven packages. |
| `cabal.project.checked` | The checked build (§2.7): checked indexing, and the kernels' assertions. |
| `.ormolu` | ormolu's fixities and re-exports (§2.5). Copied from canopy. Not style config. |
| `.hlint.yaml`, `lint/` | §2.6's layering rules, their fixtures, and `lint/check-layering.sh`. |
| `scripts/` | `check-common-stanzas.sh`, `check-licences.sh`, `check-haddock.py`, `check-allocation.py`, `check-notices.py`. |
| `THIRD-PARTY-NOTICES.md` | Every ported file and its upstream's licence, and the form of a port's header (§22.3). |
| `.github/` | `workflows/ci.yml` (§2.8), and `renovate.json`, which moves the workflow's actions only. |

## Rules

1. **A decision that changes changes `DESIGN.md` in the same commit** (§2.9). D-numbers and section
   numbers are cited from elsewhere, so keep them stable. A deferred decision whose trigger fires
   gets an answer, not a deletion.
2. **One `PLAN.md` step is one pull request**, and it meets `PLAN.md`'s "Every PR" list.
3. **House style is §2.3–§2.7, so it is not re-litigated.** In short:
   - relude through the `nesterov-prelude` mixins
   - pure functions and `ST`; no effect system (D7)
   - `optics`, never `lens`: record dot to read, labels to update
   - explicit export lists
   - no partial functions, no `unsafePerformIO`, and no `error` for a condition data can cause
   - Haddock on every export
4. **The common stanzas are copied into every `.cabal`.** Change all seven together. Any extension
   beyond the three in the stanza is declared per module.
5. **Each package's `LICENSE` is a copy of the root's, not a symlink.** Change all eight together.
6. **An external dependency enters a `.cabal` with the first module that imports it.** §2.1's table
   says which ones a package may have.
7. **A test suite's tests live in `Test.*` modules**, not in its `Main`.
8. **Ormolu reads `default-extensions` from each package's `.cabal`. Never pass `--no-cabal`.**
9. **Nothing is taken from GPL-licensed source** (§22.3), and a port carries its upstream's
   header and a row in `THIRD-PARTY-NOTICES.md`, which shows the form of both.
10. **Layering is a lint rule, by module name, across packages** (§2.6). `.hlint.yaml`'s lists are
    allow-lists: a new solver namespace adds its own line, a new kernel namespace is added to rule 6,
    and a new rule comes with a `reported` and an `allowed` fixture.

## Toolchain and commands

GHC 9.12.4, cabal 3.16.1.0, ormolu 0.8.0.2, hlint 3.10 and doctest 0.25.0 (§2.2). Everything runs
from the root:

- Build: `cabal build all --enable-tests --enable-benchmarks --ghc-options=-Werror`
- Test: `cabal test all`, then the checked build, which has its own build directory:
  `cabal test all --project-file=cabal.project.checked --builddir=dist-checked`
- CI's QuickCheck seed: set `TASTY_QUICKCHECK_REPLAY` to the value in `.github/workflows/ci.yml`.
- Regression corpus alone (`nesterov/test/corpus/`, §16.3; the test commands include it):
  `cabal test nesterov-corpus --test-show-details=direct`
- Doctest, one library at a time (`nesterov-linalg`, `nesterov`, `nesterov-model`,
  `nesterov-blackbox`):
  `cabal repl --with-repl=doctest --repl-options=-Wno-missing-export-lists lib:nesterov`
- Haddock: `cabal haddock all 2>&1 | python3 scripts/check-haddock.py`
- Allocation gate, one package at a time (the five with a `bench/`), here `nesterov-linalg`:
  `cabal bench nesterov-linalg-micro --enable-tests --enable-benchmarks --ghc-options=-Werror --benchmark-options="--hide-progress --csv /tmp/out.csv"`,
  then `python3 scripts/check-allocation.py nesterov-linalg/bench/baseline/ghc-9.12.4.csv /tmp/out.csv`.
  A new benchmark needs a baseline row. Regenerate a baseline (copy the CSV over it) only on purpose,
  in a commit that says why.
- Lint: `hlint --ignore-glob='lint/fixtures/**' .`, `lint/check-layering.sh`,
  `scripts/check-common-stanzas.sh`, `scripts/check-licences.sh` and
  `python3 scripts/check-notices.py`
- Format: `ormolu --mode check $(git ls-files '*.hs')`
