module Main (main) where

import Bench.Nesterov.IO qualified
import Test.Tasty.Bench (defaultMain)

main :: IO ()
main = defaultMain [Bench.Nesterov.IO.benchmarks]
