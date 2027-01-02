# nesterov

An optimization library in Haskell with a convex core: a suite of solvers, one front end that
chooses among them, and a disciplined-convex-programming modelling language whose rules are checked
by GHC's type checker. The goals, in order, are robustness and speed, and no result claims more than
its method can prove.

Around that core, the design adds:

- **Mixed-integer programming:** branch and cut for linear, quadratic and conic problems.
- **Nonconvex optimization:** local nonlinear programming, nonlinear least squares, and global
  optimization by spatial branch and bound.
- **Black-box optimization** (`nesterov-blackbox`), for objectives that can only be evaluated, and
  may be noisy or expensive: Nelder–Mead, BOBYQA, COBYLA, CMA-ES, differential evolution and
  Bayesian optimization. The methods work by ask and tell, so the caller runs the evaluations.

**Status: M0, infrastructure, is done, and the kernels (M1) are under way.** The seven packages exist
and are wired, and there is no solver yet. [`DESIGN.md`](./DESIGN.md) is the architecture, and
[`PLAN.md`](./PLAN.md) breaks its milestones into steps and records which are done.

The library is named for Yurii Nesterov, whose work runs through most of it. The project is not
affiliated with him.

## Building

GHC 9.12.4 and cabal 3.16.1.0:

```sh
cabal build all
cabal test all
```

## Prior work

The library is modelled on [Clarabel](https://github.com/oxfordcontrol/Clarabel.rs),
[OSQP](https://osqp.org), [SCS](https://github.com/cvxgrp/scs),
[HiGHS](https://github.com/ERGO-Code/HiGHS) and [CVXPY](https://www.cvxpy.org), and on what MOSEK's
public documentation and papers say about robustness. `DESIGN.md` §3 says what is taken from each,
and §22 lists every source and its licence.

If you publish results obtained with this library, please cite the papers of the algorithms you
used. `DESIGN.md` §22.1 lists them by component.

## Licence

BSD-3-Clause. A file ported from another project keeps that project's licence, and
[`THIRD-PARTY-NOTICES.md`](./THIRD-PARTY-NOTICES.md) lists every one. There are none yet.
