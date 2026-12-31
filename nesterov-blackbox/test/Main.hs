module Main (main) where

import Test.Nesterov.BlackBox qualified
import Test.Tasty (defaultMain)

main :: IO ()
main = defaultMain Test.Nesterov.BlackBox.tests
