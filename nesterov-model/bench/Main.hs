module Main (main) where

import Bench.Nesterov.DCP qualified
import Test.Tasty.Bench (defaultMain)

main :: IO ()
main = defaultMain [Bench.Nesterov.DCP.benchmarks]
