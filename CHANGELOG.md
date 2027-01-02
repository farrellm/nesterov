# Changelog

Written as changes land, not at release (DESIGN.md §2.9).

## Unreleased

### M1: kernels

- Vectors (M1.1): `Nesterov.LinAlg.Vector` has immutable and mutable vectors whose types carry their
  dimension, and `copy`, `fill`, `scale`, `axpy`, `dot`, the 1-, 2- and ∞-norms, and the check for
  non-finite values, none of which allocates. The 2-norm does not overflow or underflow unless the norm
  itself does. CI runs the test suites with a fixed QuickCheck seed (DESIGN.md §2.8 step 2).

### M0: infrastructure

- The skeleton (M0.1): seven packages under one `cabal.project`, each a stub module and a smoke test,
  wired along DESIGN.md §1.3's edges: `nesterov-prelude`, `nesterov-linalg`, `nesterov`,
  `nesterov-model`, `nesterov-io`, `nesterov-blackbox` and `nesterov-bench`. The relude prelude
  through mixins (§2.3), and the common stanzas (§2.4) with `scripts/check-common-stanzas.sh`. Each
  package carries a copy of the root `LICENSE`, and `scripts/check-licences.sh` keeps the copies
  equal; DESIGN.md §2.8 step 5 runs it.
- Lint and layering (M0.2): `.hlint.yaml` with DESIGN.md §2.6's seven rules, and
  `lint/check-layering.sh`, which checks them against the fixtures in
  `lint/fixtures/{reported,allowed}`. A solver namespace the rules do not list yet is reported, not
  ignored. The scaling modules are named `Nesterov.Scaling.**` (§2.6 rule 4).
- CI (M0.3): `.github/workflows/ci.yml` runs steps 1–3, 5 and 6 of DESIGN.md §2.8 (build with
  `-Werror`, tests, doctests, hlint with the three check scripts, and ormolu) on every pull request
  and on `master`, with the cabal store cached on the build plan. `.github/renovate.json` moves the
  workflow's actions and nothing else.
- The Haddock floor (M0.4): `scripts/check-haddock.py` fails when any module documents less than 100%
  of its exports, and CI runs it on `cabal haddock all` as step 7 of DESIGN.md §2.8.
- The allocation gate (M0.5): a `tasty-bench` suite, `<package>-micro`, in each library package except
  the prelude, with a baseline in `bench/baseline/ghc-9.12.4.csv`. `scripts/check-allocation.py` fails
  when a benchmark allocates more than its baseline or has none, and CI runs it as step 8 of
  DESIGN.md §2.8.
- The `checked` flag (M0.6): `cabal.project.checked` builds `nesterov-linalg`, `nesterov` and
  `nesterov-blackbox` with checked indexing and the kernels' assertions, and CI runs every test suite
  with it as well. `Nesterov.LinAlg.Index` is the one module that indexes without a bounds check, and
  a lint rule keeps its functions to the kernel namespaces (DESIGN.md §2.6 rule 6, §2.7).
- Notices (M0.7): `THIRD-PARTY-NOTICES.md` holds the policy on ported code, the form of a port's
  header, and a table of ported files, which is empty. `scripts/check-notices.py` fails when a header,
  its row or its licence text is missing or they disagree, and CI runs it as step 9 of DESIGN.md §2.8.
- The corpus runner (M0.8): `nesterov/test/corpus/` will hold a problem file and a `.expect` file for
  each fixed bug, in the format its `README.md` describes, and is empty. The suite `nesterov-corpus` in
  `nesterov-bench` fails when a case misses its outcome, objective or iteration count, or when a file
  belongs to no case. CI's test step runs it, as step 10 of DESIGN.md §2.8.
- Bibliography, licences and data terms (M0.9): DESIGN.md §22's entries, software licences and
  benchmark-set terms that are cited before M16 were checked against their sources, and §22.5 records
  how. §3.6 is corrected from [ART03] and [AA00]. [CVXPYBench] has no licence, so its models are not
  ported. A corpus case copied from a benchmark set needs terms that permit redistribution (§22.4).
