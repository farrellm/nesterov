module Main (main) where

import Test.Nesterov.Bench qualified
import Test.Tasty (defaultMain)

main :: IO ()
main = defaultMain Test.Nesterov.Bench.tests
