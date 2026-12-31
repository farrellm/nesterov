module Main (main) where

import Test.Nesterov qualified
import Test.Tasty (defaultMain)

main :: IO ()
main = defaultMain Test.Nesterov.tests
