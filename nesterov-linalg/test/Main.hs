module Main (main) where

import Test.Nesterov.LinAlg qualified
import Test.Tasty (defaultMain)

main :: IO ()
main = defaultMain Test.Nesterov.LinAlg.tests
