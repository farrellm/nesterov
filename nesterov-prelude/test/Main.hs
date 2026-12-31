module Main (main) where

import Test.Nesterov.Prelude qualified
import Test.Tasty (defaultMain)

main :: IO ()
main = defaultMain Test.Nesterov.Prelude.tests
