module Main (main) where

import Test.Nesterov.IO qualified
import Test.Tasty (defaultMain)

main :: IO ()
main = defaultMain Test.Nesterov.IO.tests
