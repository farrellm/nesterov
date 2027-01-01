# nesterov

Problem forms, cones, the robustness layer, every solver and the front end (`DESIGN.md` §5–§11, §13,
§14), and the untyped expression term (D27). Modules are layered (§2.6): a solver sees neither the
original space nor another solver, and only the verifier builds an outcome. The library is compiled
with `-O2` (D6).

`test/corpus/` is the regression corpus (§16.3). `nesterov-bench` runs it, because the readers it needs
depend on this package.

M0 is a skeleton (`version`, `components`). Problem forms arrive in M2 and the first solver in M3.
