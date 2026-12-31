# Changelog

Written as changes land, not at release (DESIGN.md §2.9).

## Unreleased

### M0: infrastructure

- The skeleton (M0.1): seven packages under one `cabal.project`, each a stub module and a smoke test,
  wired along DESIGN.md §1.3's edges: `nesterov-prelude`, `nesterov-linalg`, `nesterov`,
  `nesterov-model`, `nesterov-io`, `nesterov-blackbox` and `nesterov-bench`. The relude prelude
  through mixins (§2.3), and the common stanzas (§2.4) with `scripts/check-common-stanzas.sh`. Each
  package carries a copy of the root `LICENSE`, and `scripts/check-licences.sh` keeps the copies
  equal; DESIGN.md §2.8 step 5 runs it.
