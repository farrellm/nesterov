# nesterov-model

The typed modelling language (`DESIGN.md` §12): `Nesterov.DCP.*` for convex models and
`Nesterov.Model.Nonlinear.*` for nonlinear ones (§14.11). It is a facade: the untyped term, its
checks and canonicalization live in `nesterov` (D27). It is the only library that depends on
`linear`.

M0 is a skeleton (`version`, `components`). The language arrives in M9.
