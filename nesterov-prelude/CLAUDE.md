# nesterov-prelude

One module, `Nesterov.Prelude`: relude, whole (`DESIGN.md` §2.3). Every stanza of every other
package builds against it in place of `base`'s `Prelude`.

Each consuming stanza carries the same two `mixins` lines, with the bare package name in both
`build-depends` and `mixins`:

```cabal
  build-depends:    base, nesterov-prelude, ...
  mixins:
    base hiding (Prelude),
    nesterov-prelude (Nesterov.Prelude as Prelude)
```

The library itself depends on `relude` alone, through `relude (Relude as Prelude)` and a bare
`relude`. A collision with another dependency is subtracted here, once, not hidden per module.
