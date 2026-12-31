# nesterov-linalg

The kernels (`DESIGN.md` §4): vectors, sparse matrices, ordering, LDLᵀ, dense factorizations and
Krylov methods. It knows nothing of optimization problems. §4.6 has the rules for kernel code, and
§2.6 rules 1 and 6 say where unchecked indexing may be used. The library is compiled with `-O2` (D6).

M0 is a skeleton (`version`, `components`). The kernels arrive in M1.
