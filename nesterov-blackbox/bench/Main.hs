module Main (main) where

import Bench.Nesterov.BlackBox qualified
import Test.Tasty.Bench (defaultMain)

main :: IO ()
main = defaultMain [Bench.Nesterov.BlackBox.benchmarks]
