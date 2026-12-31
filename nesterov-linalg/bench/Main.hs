module Main (main) where

import Bench.Nesterov.LinAlg qualified
import Test.Tasty.Bench (defaultMain)

main :: IO ()
main = defaultMain [Bench.Nesterov.LinAlg.benchmarks]
