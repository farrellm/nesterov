# nesterov-bench

The benchmark harness (`DESIGN.md` §17). It is not published, and it is the one package that may
depend on all the others.

M0 is a skeleton (`version`, `components`), whose test exercises every package edge of §1.3. The
harness arrives in M2.10.

`test-corpus/` is the suite `nesterov-corpus`, which runs the cases of `../nesterov/test/corpus/`
(§16.3). That directory's `README.md` describes the format. A new solver gets a row in the table in
`Test.Nesterov.Corpus`. `test-corpus/fixtures/` is for the runner's own tests: one case passes
and the rest must fail.
