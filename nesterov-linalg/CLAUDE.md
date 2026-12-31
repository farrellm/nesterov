# nesterov-linalg

The kernels (`DESIGN.md` §4): vectors, sparse matrices, ordering, LDLᵀ, dense factorizations and
Krylov methods. It knows nothing of optimization problems. §4.6 has the rules for kernel code, and
§2.6 rules 1 and 6 say where unchecked indexing may be used. The library is compiled with `-O2` (D6).

`Nesterov.LinAlg.Index` has two versions, in `src-unchecked/` and `src-checked/`, chosen by the
`checked` flag (§2.7). Change both together, and add a new function's name to `.hlint.yaml`'s rule 6.
A kernel's internal assertions are `assert` from `Control.Exception`, which only the checked build
runs.

Beyond that, M0 is a skeleton (`version`, `components`). The kernels arrive in M1.
