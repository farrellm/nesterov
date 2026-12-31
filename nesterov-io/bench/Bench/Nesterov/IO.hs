-- | M0 benchmark: something small that allocates, so that the allocation gate
-- has a row to check (DESIGN.md §2.8 step 8).
module Bench.Nesterov.IO (benchmarks) where

import Nesterov.IO (components)
import Test.Tasty.Bench (Benchmark, bench, bgroup, nf)

-- | The benchmark tree.
benchmarks :: Benchmark
benchmarks =
  bgroup
    "nesterov-io"
    [ bench "render the components" $
        nf (foldMap (\(name, v) -> name <> " " <> v <> "\n")) components
    ]
