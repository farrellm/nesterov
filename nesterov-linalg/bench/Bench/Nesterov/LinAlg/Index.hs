-- | Loops over the indexing module, which must compile to loops that do not
-- allocate per element (DESIGN.md §4.6 rule 1).
module Bench.Nesterov.LinAlg.Index (benchmarks) where

import Control.Monad.ST (ST, stToIO)
import Data.Vector.Storable (Vector)
import Data.Vector.Storable qualified as V
import Data.Vector.Storable.Mutable (MVector)
import Data.Vector.Storable.Mutable qualified as MV
import Nesterov.LinAlg.Index (indexAt, modifyAt, readAt, writeAt)
import Test.Tasty.Bench (Benchmark, bench, bgroup, env, whnf, whnfIO)

-- | The benchmark tree. The loops are short, and the buffer is allocated outside
-- the benchmark, so that the allocation gate's slack stays below the size of a
-- heap object (@scripts/check-allocation.py@).
benchmarks :: Benchmark
benchmarks =
  env (stToIO (MV.new (V.length input))) $ \out ->
    bgroup
      "Index"
      [ bench "sum 500 by indexAt" $ whnf total input,
        bench "prefix sums of 500 by readAt, writeAt and modifyAt" $ whnfIO (stToIO (prefixSums input out))
      ]
  where
    input = V.generate 500 fromIntegral

total :: Vector Double -> Double
total v = go 0 0
  where
    go :: Double -> Int -> Double
    go !acc i
      | i == V.length v = acc
      | otherwise = go (acc + indexAt v i) (i + 1)

-- | Writes the prefix sums of a vector into a buffer of the same length.
prefixSums :: Vector Double -> MVector s Double -> ST s ()
prefixSums v out = go 0
  where
    go i
      | i == V.length v = pass
      | otherwise = do
          writeAt out i (indexAt v i)
          when (i > 0) $ do
            before <- readAt out (i - 1)
            modifyAt out (+ before) i
          go (i + 1)
