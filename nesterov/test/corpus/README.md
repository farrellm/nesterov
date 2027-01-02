# The regression corpus

Every fixed bug adds its problem here (`DESIGN.md` §16.3). The suite that runs the cases is
`nesterov-corpus`, in `nesterov-bench`, because the readers of problem files are in packages that
depend on `nesterov`.

A case is a problem file, in a format that `nesterov-bench` or `nesterov-io` reads, and an
expectation beside it, `<case>.expect`. Two cases may share a problem, for example to run it with
two solvers. There are no subdirectories, and a file that no expectation names fails the suite.

A committed problem is redistributed. One copied from a benchmark set needs terms that permit it,
named in a comment in its expectation (`DESIGN.md` §22.4).

```
# What the bug was, and why this answer is right.
problem: dependent-rows.mps
solver: ipm
outcome: Solved Full
objective: -464.75314
iterations: 9
```

| Field | Meaning |
| :--- | :--- |
| `problem` | The problem's file name. |
| `solver` | A name from the table in `nesterov-bench/test-corpus/Test/Nesterov/Corpus.hs`. |
| `outcome` | The outcome's constructor, and its accuracy or stop reason if it has one (§5.4). |
| `objective` | The known optimal value, in the problem's own sense. Left out when the outcome holds no solution. |
| `iterations` | The solver's iteration count, compared exactly (D13). `0` if it was refused. |
| `tolerance` | Optional: how far the objective may be off, relative to `max(1, \|objective\|)`. The default is `1e-6`. |

A line that starts with `#` is a comment. When a count changes, read the change before you accept it,
and say in the commit why the new behaviour is right.
