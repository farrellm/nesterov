module Main (main) where

import Test.Nesterov.DCP qualified
import Test.Tasty (defaultMain)

main :: IO ()
main = defaultMain Test.Nesterov.DCP.tests
