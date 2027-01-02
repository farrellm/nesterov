-- | M0 benchmark: something small that allocates, so that the allocation gate
-- has a row to check (DESIGN.md §2.8 step 8).
module Bench.Nesterov.LinAlg (benchmarks) where

import Bench.Nesterov.LinAlg.Index qualified
import Bench.Nesterov.LinAlg.Vector qualified
import Nesterov.LinAlg (components)
import Test.Tasty.Bench (Benchmark, bench, bgroup, nf)

-- | The benchmark tree.
benchmarks :: Benchmark
benchmarks =
  bgroup
    "nesterov-linalg"
    [ bench "render the components" $
        nf (foldMap (\(name, v) -> name <> " " <> v <> "\n")) components,
      Bench.Nesterov.LinAlg.Index.benchmarks,
      Bench.Nesterov.LinAlg.Vector.benchmarks
    ]
