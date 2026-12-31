-- | Loops over the indexing module, which must compile to loops that do not
-- allocate per element (DESIGN.md §4.6 rule 1).
module Bench.Nesterov.LinAlg.Index (benchmarks) where

import Control.Monad.ST (runST)
import Data.Vector.Storable (Vector)
import Data.Vector.Storable qualified as V
import Data.Vector.Storable.Mutable qualified as MV
import Nesterov.LinAlg.Index (indexAt, modifyAt, readAt, writeAt)
import Test.Tasty.Bench (Benchmark, bench, bgroup, whnf)

-- | The benchmark tree.
benchmarks :: Benchmark
benchmarks =
  bgroup
    "Index"
    [ bench "sum 10000 by indexAt" $ whnf total input,
      -- Allocates its one buffer of 80000 bytes.
      bench "prefix sums of 10000 by readAt, writeAt and modifyAt" $ whnf prefixSums input
    ]
  where
    input = V.generate 10000 fromIntegral

total :: Vector Double -> Double
total v = go 0 0
  where
    go :: Double -> Int -> Double
    go !acc i
      | i == V.length v = acc
      | otherwise = go (acc + indexAt v i) (i + 1)

prefixSums :: Vector Double -> Double
prefixSums v = runST $ do
  let n = V.length v
  out <- MV.new n
  let go i
        | i == n = pass
        | otherwise = do
            writeAt out i (indexAt v i)
            when (i > 0) $ do
              before <- readAt out (i - 1)
              modifyAt out (+ before) i
            go (i + 1)
  go 0
  readAt out (n - 1)
