-- | The vector kernels, none of which may allocate (DESIGN.md §4.6 rule 1).
module Bench.Nesterov.LinAlg.Vector (benchmarks) where

import Control.Monad.ST (stToIO)
import Data.Vector.Storable qualified as V
import Nesterov.LinAlg.Vector
import Test.Tasty.Bench (Benchmark, bench, bgroup, env, whnfIO)

-- | The benchmark tree. The updates are repeated on one vector, so they are
-- chosen to keep its elements away from infinities and subnormal numbers.
--
-- The vectors are short so that the allocation gate's slack stays below the size
-- of a heap object (@scripts/check-allocation.py@).
benchmarks :: Benchmark
benchmarks =
  withVec (V.generate 500 (\i -> fromIntegral (i `mod` 7) - 3)) $ \x ->
    withVec (V.map (* 1e200) (toVector x)) $ \large ->
      env (stToIO (thaw x)) $ \y ->
        bgroup
          "Vector of 500"
          [ bench "copy" $ whnfIO (stToIO (copy x y)),
            bench "fill" $ whnfIO (stToIO (fill 1 y)),
            bench "scale" $ whnfIO (stToIO (scale (-1) y)),
            bench "axpy" $ whnfIO (stToIO (axpy 1e-3 x y)),
            bench "dot" $ whnfIO (stToIO (dot x y)),
            bench "norm1" $ whnfIO (stToIO (norm1 x)),
            bench "norm2" $ whnfIO (stToIO (norm2 x)),
            bench "norm2, whose square overflows" $ whnfIO (stToIO (norm2 large)),
            bench "normInf" $ whnfIO (stToIO (normInf x)),
            bench "allFinite" $ whnfIO (stToIO (allFinite x))
          ]
