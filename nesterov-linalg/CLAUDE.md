# nesterov-linalg

The kernels (`DESIGN.md` §4): vectors, sparse matrices, ordering, LDLᵀ, dense factorizations and
Krylov methods. It knows nothing of optimization problems. §4.6 has the rules for kernel code, and
§2.6 rules 1 and 6 say where unchecked indexing may be used. The library is compiled with `-O2` (D6).

`Nesterov.LinAlg.Index` has two versions, in `src-unchecked/` and `src-checked/`, chosen by the
`checked` flag (§2.7). Change both together, and add a new function's name to `.hlint.yaml`'s rule 6.
A kernel's internal assertions are `assert` from `Control.Exception`, which only the checked build
runs.

`Nesterov.LinAlg.Vector` is the API of the vectors, and `Nesterov.LinAlg.Internal.Vector` their
representation and loops. A kernel takes what it only reads as a `View`, through `Source` (§4.1). Its
benchmark's baseline row must be 0 bytes, and the benchmark must take under about 2 µs: the gate's slack
grows with the time, and from 4 µs it lets a boxed result through. These made one allocate:

- a scalar result returned lazily: use `pure $!`
- a floating-point literal with an exponent beyond about 100, which GHC builds from a `Rational` at run
  time: name it at the top level, `NOINLINE`

The other kernels arrive in the rest of M1. `Nesterov.LinAlg` is still M0's skeleton (`version`,
`components`).
